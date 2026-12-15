"""
Deterministic, checkpointable cosmic time controller (ROADMAP item 9).

Design requirements this module implements, and why:

1.  TIME IS A PURE FUNCTION OF AN INTEGER STEP INDEX, never an accumulation.
    Cosmic time spans ~1e-9 s to ~4.4e17 s. Any scheme that does
    `t += dt` accumulates rounding error that depends on how many times the
    simulation was paused and resumed, so a replay would not reproduce the
    original run bit-for-bit. Here t(phase, step) is evaluated from the phase
    endpoints every time, so restoring a checkpoint and continuing gives
    EXACTLY the same sequence of times as running straight through.

2.  THE SCALE FACTOR IS SOLVED, NOT STEPPED. a is obtained from
    Background.scale_at_age(t), so it carries the solver's own tolerance and
    never drifts.

3.  NO NEGATIVE INTEGRATION AS REWIND. Running the integrator backwards is
    not time reversal for a dissipative or stochastic system and silently
    diverges. Rewinding here means restoring a checkpoint and replaying.
    `seek()` therefore only moves forward from the nearest stored checkpoint.

4.  REPRODUCIBLE RANDOMNESS. The RNG is PCG32 implemented in pure Python
    with an explicit 64-bit state and stream. Unlike `random.Random`, its
    state is two integers, is identical across Python versions, platforms and
    builds, and serialises to JSON without loss.

5.  BRANCHES ARE DERIVED, NOT STORED. A child branch's RNG stream comes from
    hashing (parent branch id, child index), so the same branch taken twice
    is the same branch, and sibling branches never share a stream.

6.  EVERY CHECKPOINT CARRIES ITS PROVENANCE: solver version, parameter hash,
    schedule hash. Restoring a checkpoint into a differently configured
    engine raises instead of silently producing wrong physics.

7.  RENDERING IS DECOUPLED. `snapshot()` returns an immutable view; nothing
    in the rendering path can advance or perturb the solver state.

Pure standard library.
"""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

from .cosmology import Background, SOLVER_VERSION, A_MIN_VALID

__all__ = ["PCG32", "Phase", "Schedule", "CosmicClock", "Checkpoint",
           "Snapshot", "CheckpointMismatch", "DEFAULT_SCHEDULE"]

_MASK64 = (1 << 64) - 1
_MASK32 = (1 << 32) - 1
_MULT = 6364136223846793005


class CheckpointMismatch(RuntimeError):
    """Checkpoint does not belong to this engine configuration."""


def _splitmix64(x: int) -> int:
    x = (x + 0x9E3779B97F4A7C15) & _MASK64
    z = x
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & _MASK64
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & _MASK64
    return z ^ (z >> 31)


def _hash_to_u64(*parts: object) -> int:
    blob = json.dumps(parts, sort_keys=True, separators=(",", ":")).encode()
    return int.from_bytes(hashlib.sha256(blob).digest()[:8], "big")


class PCG32:
    """Minimal PCG32 (O'Neill 2014). Deterministic and portable.

    State is exactly two 64-bit integers, so a checkpoint is exact and
    version-independent, which `random.Random` cannot promise.
    """

    __slots__ = ("state", "inc")

    def __init__(self, seed: int = 0, stream: int = 0):
        self.inc = ((stream << 1) | 1) & _MASK64
        self.state = 0
        self.next_u32()
        self.state = (self.state + (seed & _MASK64)) & _MASK64
        self.next_u32()

    def next_u32(self) -> int:
        old = self.state
        self.state = (old * _MULT + self.inc) & _MASK64
        xorshifted = (((old >> 18) ^ old) >> 27) & _MASK32
        rot = (old >> 59) & 31
        return ((xorshifted >> rot) | (xorshifted << ((-rot) & 31))) & _MASK32

    def random(self) -> float:
        """Uniform in [0, 1) with 53 bits of entropy."""
        hi = self.next_u32() >> 5          # 27 bits
        lo = self.next_u32() >> 6          # 26 bits
        return ((hi << 26) | lo) * (1.0 / (1 << 53))

    def uniform(self, lo: float, hi: float) -> float:
        return lo + (hi - lo) * self.random()

    def normal(self) -> float:
        """Box-Muller. Stateless (no cached second variate), so the stream
        position after N calls is always exactly 4N u32 draws."""
        u1 = self.random()
        while u1 <= 0.0:
            u1 = self.random()
        return math.sqrt(-2.0 * math.log(u1)) * math.cos(2.0 * math.pi * self.random())

    def get_state(self) -> Dict[str, int]:
        return {"state": self.state, "inc": self.inc}

    def set_state(self, s: Dict[str, int]) -> None:
        self.state = int(s["state"]) & _MASK64
        self.inc = int(s["inc"]) & _MASK64

    @classmethod
    def from_state(cls, s: Dict[str, int]) -> "PCG32":
        r = cls.__new__(cls)
        r.set_state(s)
        return r


# ---------------------------------------------------------------------------
# Schedule
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Phase:
    """A named stretch of cosmic time with a fixed number of steps.

    spacing='log'    t(i) = t0 * (t1/t0)^(i/n)   - the usual choice: the
                     early universe needs resolution in orders of magnitude.
    spacing='linear' t(i) = t0 + (t1-t0)*i/n     - for late-time work.

    Both are pure functions of i, which is the whole point.
    """

    name: str
    t_start_s: float
    t_end_s: float
    steps: int
    spacing: str = "log"
    note: str = ""

    def __post_init__(self):
        if self.steps < 1:
            raise ValueError(f"phase {self.name!r}: steps must be >= 1")
        if self.t_end_s <= self.t_start_s:
            raise ValueError(f"phase {self.name!r}: t_end must exceed t_start")
        if self.spacing == "log" and self.t_start_s <= 0:
            raise ValueError(f"phase {self.name!r}: log spacing needs t_start > 0")
        if self.spacing not in ("log", "linear"):
            raise ValueError(f"phase {self.name!r}: unknown spacing")

    def time_at(self, i: int) -> float:
        if not 0 <= i <= self.steps:
            raise IndexError(f"step {i} outside phase {self.name!r} [0, {self.steps}]")
        if i == 0:
            return self.t_start_s
        if i == self.steps:
            return self.t_end_s
        f = i / self.steps
        if self.spacing == "log":
            return self.t_start_s * (self.t_end_s / self.t_start_s) ** f
        return self.t_start_s + (self.t_end_s - self.t_start_s) * f

    def as_dict(self) -> dict:
        return {"name": self.name, "t_start_s": self.t_start_s,
                "t_end_s": self.t_end_s, "steps": self.steps,
                "spacing": self.spacing}


class Schedule:
    """An ordered list of phases spanning the whole run."""

    def __init__(self, phases: Sequence[Phase]):
        if not phases:
            raise ValueError("schedule needs at least one phase")
        for p, q in zip(phases[:-1], phases[1:]):
            if abs(q.t_start_s / p.t_end_s - 1.0) > 1e-12:
                raise ValueError(
                    f"phases {p.name!r} and {q.name!r} are not contiguous: "
                    f"{p.t_end_s:g} != {q.t_start_s:g}")
        self.phases: Tuple[Phase, ...] = tuple(phases)

    @property
    def total_steps(self) -> int:
        return sum(p.steps for p in self.phases)

    @property
    def t_start_s(self) -> float:
        return self.phases[0].t_start_s

    @property
    def t_end_s(self) -> float:
        return self.phases[-1].t_end_s

    def locate(self, global_step: int) -> Tuple[int, int]:
        """Map a global step index to (phase index, step within phase)."""
        if global_step < 0 or global_step > self.total_steps:
            raise IndexError(f"global step {global_step} outside "
                             f"[0, {self.total_steps}]")
        n = global_step
        for pi, p in enumerate(self.phases):
            if n <= p.steps:
                return pi, n
            n -= p.steps
        return len(self.phases) - 1, self.phases[-1].steps

    def time_at(self, global_step: int) -> float:
        pi, si = self.locate(global_step)
        return self.phases[pi].time_at(si)

    def schedule_hash(self) -> str:
        blob = json.dumps([p.as_dict() for p in self.phases],
                          sort_keys=True, separators=(",", ":")).encode()
        return hashlib.sha256(blob).hexdigest()

    def as_dict(self) -> dict:
        return {"phases": [p.as_dict() for p in self.phases],
                "hash": self.schedule_hash()}


def default_schedule(background: Background) -> Schedule:
    """A schedule spanning the solver's whole validity domain.

    The lower bound is the time at A_MIN_VALID, i.e. roughly the end of
    e+e- annihilation. Starting earlier would be outside the background's
    stated domain, and the engine refuses to pretend otherwise.
    """
    t0 = background.age(A_MIN_VALID)
    t_eq = background.age(1.0 / (1.0 + background.z_equality()))
    t_rec = background.age(1.0 / (1.0 + 1089.80))
    t_now = background.age(1.0)
    return Schedule([
        Phase("radiation", t0, t_eq, 2000, "log",
              "e+e- annihilation to matter-radiation equality"),
        Phase("pre_recombination", t_eq, t_rec, 500, "log",
              "equality to last scattering (z* from Planck, not solved here)"),
        Phase("matter_and_dark_energy", t_rec, t_now, 4000, "log",
              "last scattering to today"),
    ])


DEFAULT_SCHEDULE = default_schedule


# ---------------------------------------------------------------------------
# Checkpoint / snapshot
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class Checkpoint:
    """A complete, JSON-serialisable description of the clock's state."""

    format_version: int
    solver_version: str
    parameter_hash: str
    schedule_hash: str
    parameter_set: str
    branch_id: str
    branch_parent: Optional[str]
    global_step: int
    seed: int
    rng: Dict[str, int]
    subsystem_steps: Dict[str, int]
    t_seconds: float

    def to_json(self, **kw) -> str:
        return json.dumps(self.as_dict(), sort_keys=True, **kw)

    def as_dict(self) -> dict:
        d = {
            "format_version": self.format_version,
            "solver_version": self.solver_version,
            "parameter_hash": self.parameter_hash,
            "schedule_hash": self.schedule_hash,
            "parameter_set": self.parameter_set,
            "branch_id": self.branch_id,
            "branch_parent": self.branch_parent,
            "global_step": self.global_step,
            "seed": self.seed,
            "rng": dict(self.rng),
            "subsystem_steps": dict(self.subsystem_steps),
            "t_seconds": self.t_seconds,
        }
        d["digest"] = hashlib.sha256(
            json.dumps(d, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest()
        return d

    @classmethod
    def from_dict(cls, d: dict) -> "Checkpoint":
        d = dict(d)
        claimed = d.pop("digest", None)
        if claimed is not None:
            actual = hashlib.sha256(
                json.dumps(d, sort_keys=True, separators=(",", ":")).encode()
            ).hexdigest()
            if actual != claimed:
                raise CheckpointMismatch(
                    "checkpoint digest does not match its contents "
                    "(file corrupted or hand-edited)")
        return cls(**d)

    @classmethod
    def from_json(cls, s: str) -> "Checkpoint":
        return cls.from_dict(json.loads(s))


@dataclass(frozen=True)
class Snapshot:
    """Immutable read-only view for renderers and diagnostics.

    Deliberately contains no reference to the clock, so nothing downstream of
    it can advance or mutate the simulation (ROADMAP item 9: "rendering
    independent of solver").
    """

    global_step: int
    total_steps: int
    phase: str
    t_seconds: float
    t_years: float
    scale_factor: float
    redshift: float
    H_km_s_Mpc: float
    branch_id: str
    parameter_set: str
    solver_version: str


CHECKPOINT_FORMAT_VERSION = 1


# ---------------------------------------------------------------------------
# The clock
# ---------------------------------------------------------------------------

class CosmicClock:
    """Deterministic cosmic time controller."""

    def __init__(self, background: Optional[Background] = None,
                 schedule: Optional[Schedule] = None,
                 seed: int = 0,
                 branch_id: str = "root",
                 branch_parent: Optional[str] = None,
                 subsystems: Optional[Dict[str, float]] = None):
        """
        subsystems: name -> maximum allowed substep in *ln a*. Each subsystem
        is told how many substeps to take between two global steps; the count
        is integer arithmetic on exactly reproducible endpoints, so it is the
        same on every replay. The clock does not run the subsystems, it only
        schedules them.
        """
        self.background = background if background is not None else Background()
        self.schedule = schedule if schedule is not None else default_schedule(
            self.background)
        self.seed = int(seed)
        self.branch_id = branch_id
        self.branch_parent = branch_parent
        self.subsystem_max_dlna: Dict[str, float] = dict(subsystems or {})
        self.subsystem_steps: Dict[str, int] = {
            k: 0 for k in self.subsystem_max_dlna}

        self._global_step = 0
        self._rng = PCG32(seed=self.seed,
                          stream=_hash_to_u64("branch", self.branch_id))
        self._a_cache: Dict[int, float] = {}
        self._a_fast: Dict[int, float] = {}
        self._checkpoints: Dict[int, Checkpoint] = {}
        self.store_checkpoint()

    # -- identity ------------------------------------------------------
    @property
    def parameter_hash(self) -> str:
        return self.background.params.parameter_hash()

    @property
    def schedule_hash(self) -> str:
        return self.schedule.schedule_hash()

    @property
    def rng(self) -> PCG32:
        return self._rng

    # -- position ------------------------------------------------------
    @property
    def global_step(self) -> int:
        return self._global_step

    @property
    def t(self) -> float:
        """Cosmic time in seconds. A pure function of the step index."""
        return self.schedule.time_at(self._global_step)

    @property
    def phase_name(self) -> str:
        pi, _ = self.schedule.locate(self._global_step)
        return self.schedule.phases[pi].name

    @property
    def a(self) -> float:
        """Scale factor, solved from t (never accumulated)."""
        s = self._global_step
        if s not in self._a_cache:
            self._a_cache[s] = self.background.scale_at_age(self.t)
        return self._a_cache[s]

    @property
    def z(self) -> float:
        return 1.0 / self.a - 1.0

    @property
    def finished(self) -> bool:
        return self._global_step >= self.schedule.total_steps

    # -- advancing -----------------------------------------------------
    def _a_at_step(self, step: int) -> float:
        """Cached scale factor at a step index.

        Uses the solver's table interpolation (exact=False) because the
        result feeds an integer ceil(); refining to 1e-13 would change
        nothing and costs a full quadrature per call. Still a pure function
        of the step index, so replay is unaffected.
        """
        hit = self._a_fast.get(step)
        if hit is None:
            hit = self.background.scale_at_age(self.schedule.time_at(step),
                                               exact=False)
            self._a_fast[step] = hit
        return hit

    def substeps_for(self, name: str, from_step: int, to_step: int) -> int:
        """How many substeps a subsystem needs across [from_step, to_step].

        Integer arithmetic on reproducible endpoints, so identical on replay.
        """
        max_dlna = self.subsystem_max_dlna[name]
        a0 = self._a_at_step(from_step)
        a1 = self._a_at_step(to_step)
        dlna = abs(math.log(a1) - math.log(a0))
        return max(1, int(math.ceil(dlna / max_dlna)))

    def advance(self, n: int = 1) -> Snapshot:
        """Advance n global steps. Forward only."""
        if n < 1:
            raise ValueError("advance() moves forward only; to go back, "
                             "restore a checkpoint and replay")
        target = self._global_step + n
        if target > self.schedule.total_steps:
            raise IndexError(
                f"cannot advance to step {target}: schedule ends at "
                f"{self.schedule.total_steps}")
        for _ in range(n):
            nxt = self._global_step + 1
            for name in self.subsystem_max_dlna:
                self.subsystem_steps[name] += self.substeps_for(
                    name, self._global_step, nxt)
            self._global_step = nxt
        return self.snapshot()

    def seek(self, global_step: int) -> Snapshot:
        """Move to a step. Backwards means restore-then-replay, never reverse
        integration."""
        if global_step == self._global_step:
            return self.snapshot()
        if global_step > self._global_step:
            return self.advance(global_step - self._global_step)
        earlier = [s for s in self._checkpoints if s <= global_step]
        if not earlier:
            raise RuntimeError(
                f"cannot rewind to step {global_step}: no checkpoint at or "
                f"before it. Reverse integration is not supported because it "
                f"is not time reversal for stochastic or dissipative "
                f"subsystems. Store checkpoints more often.")
        self.restore(self._checkpoints[max(earlier)])
        return self.advance(global_step - self._global_step) \
            if global_step > self._global_step else self.snapshot()

    # -- checkpointing -------------------------------------------------
    def checkpoint(self) -> Checkpoint:
        return Checkpoint(
            format_version=CHECKPOINT_FORMAT_VERSION,
            solver_version=SOLVER_VERSION,
            parameter_hash=self.parameter_hash,
            schedule_hash=self.schedule_hash,
            parameter_set=self.background.params.name,
            branch_id=self.branch_id,
            branch_parent=self.branch_parent,
            global_step=self._global_step,
            seed=self.seed,
            rng=self._rng.get_state(),
            subsystem_steps=dict(self.subsystem_steps),
            t_seconds=self.t,
        )

    def store_checkpoint(self) -> Checkpoint:
        cp = self.checkpoint()
        self._checkpoints[self._global_step] = cp
        return cp

    def restore(self, cp: Checkpoint, *, strict: bool = True) -> None:
        if strict:
            if cp.solver_version != SOLVER_VERSION:
                raise CheckpointMismatch(
                    f"checkpoint was written by {cp.solver_version}, this is "
                    f"{SOLVER_VERSION}")
            if cp.parameter_hash != self.parameter_hash:
                raise CheckpointMismatch(
                    f"checkpoint parameter hash {cp.parameter_hash[:12]} != "
                    f"current {self.parameter_hash[:12]}: the cosmology "
                    f"differs, so replay would not reproduce the run")
            if cp.schedule_hash != self.schedule_hash:
                raise CheckpointMismatch(
                    f"checkpoint schedule hash {cp.schedule_hash[:12]} != "
                    f"current {self.schedule_hash[:12]}")
        self._global_step = cp.global_step
        self.seed = cp.seed
        self._rng = PCG32.from_state(cp.rng)
        self.subsystem_steps = dict(cp.subsystem_steps)
        for k in self.subsystem_max_dlna:
            self.subsystem_steps.setdefault(k, 0)

    # -- branching -----------------------------------------------------
    def branch(self, label: str) -> "CosmicClock":
        """Fork a child run at the current step with an independent RNG stream.

        The child's stream is derived from (parent branch id, label), so the
        same branch created twice is identical, and siblings never collide.
        """
        child_id = f"{self.branch_id}/{label}"
        child = CosmicClock(
            background=self.background, schedule=self.schedule,
            seed=self.seed, branch_id=child_id, branch_parent=self.branch_id,
            subsystems=dict(self.subsystem_max_dlna))
        child._global_step = self._global_step
        child.subsystem_steps = dict(self.subsystem_steps)
        child._rng = PCG32(seed=self.seed, stream=_hash_to_u64("branch", child_id))
        child._checkpoints = {self._global_step: child.checkpoint()}
        return child

    # -- output --------------------------------------------------------
    def snapshot(self) -> Snapshot:
        a = self.a
        return Snapshot(
            global_step=self._global_step,
            total_steps=self.schedule.total_steps,
            phase=self.phase_name,
            t_seconds=self.t,
            t_years=self.t / 31_557_600.0,
            scale_factor=a,
            redshift=1.0 / a - 1.0,
            H_km_s_Mpc=self.background.H_km_s_Mpc(a),
            branch_id=self.branch_id,
            parameter_set=self.background.params.name,
            solver_version=SOLVER_VERSION,
        )


if __name__ == "__main__":
    bg = Background()
    clk = CosmicClock(bg, seed=20261212, subsystems={"nbody": 0.01})
    print("schedule hash  ", clk.schedule_hash[:16])
    print("parameter hash ", clk.parameter_hash[:16])
    for step in (0, 1000, 2000, 2500, 4000, 6500):
        clk.seek(step)
        s = clk.snapshot()
        print(f"  step {s.global_step:5d}  {s.phase:24s} t={s.t_seconds:12.5e} s  "
              f"z={s.redshift:12.4e}  a={s.scale_factor:.6e}")
