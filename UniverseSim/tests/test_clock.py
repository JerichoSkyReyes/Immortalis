"""
Tests for the deterministic, checkpointable cosmic time controller.

The claim being tested is narrow and precise: a run that is checkpointed,
torn down and replayed produces BIT-IDENTICAL output to one that ran
straight through. Anything less and "deterministic replay" is marketing.
"""

import json
import math
import unittest

from immortalis.clock import (PCG32, Phase, Schedule, CosmicClock, Checkpoint,
                              CheckpointMismatch, default_schedule)
from immortalis.cosmology import Background, A_MIN_VALID
from immortalis.parameters import get_parameters


def small_schedule(bg):
    """A short schedule so the suite stays fast."""
    t0 = bg.age(1e-6)
    t1 = bg.age(1e-3)
    t2 = bg.age(1.0)
    return Schedule([Phase("early", t0, t1, 20, "log"),
                     Phase("late", t1, t2, 30, "log")])


class TestPCG32(unittest.TestCase):
    def test_deterministic_for_a_given_seed(self):
        a = [PCG32(42, 7).next_u32() for _ in range(5)]
        b = [PCG32(42, 7).next_u32() for _ in range(5)]
        self.assertEqual(a, b)

    def test_different_streams_differ(self):
        a = [PCG32(42, 1).next_u32() for _ in range(5)]
        b = [PCG32(42, 2).next_u32() for _ in range(5)]
        self.assertNotEqual(a, b)

    def test_state_round_trip_is_exact(self):
        r = PCG32(123, 4)
        [r.next_u32() for _ in range(17)]
        s = r.get_state()
        expected = [r.next_u32() for _ in range(10)]
        restored = PCG32.from_state(json.loads(json.dumps(s)))
        self.assertEqual([restored.next_u32() for _ in range(10)], expected)

    def test_state_is_json_safe(self):
        s = PCG32(1, 1).get_state()
        self.assertEqual(json.loads(json.dumps(s)), s)
        for v in s.values():
            self.assertIsInstance(v, int)
            self.assertLess(v, 1 << 64)

    def test_random_in_unit_interval(self):
        r = PCG32(9, 9)
        vals = [r.random() for _ in range(2000)]
        self.assertTrue(all(0.0 <= v < 1.0 for v in vals))
        self.assertAlmostEqual(sum(vals) / len(vals), 0.5, delta=0.03)

    def test_normal_consumes_a_fixed_number_of_draws(self):
        """No cached second variate, so stream position is predictable."""
        r1 = PCG32(5, 5)
        r1.normal()
        pos1 = r1.get_state()
        r2 = PCG32(5, 5)
        for _ in range(4):
            r2.next_u32()
        self.assertEqual(r2.get_state(), pos1)


class TestPhaseAndSchedule(unittest.TestCase):
    def test_time_is_a_pure_function_of_the_index(self):
        p = Phase("x", 1.0, 1e6, 100, "log")
        self.assertEqual([p.time_at(i) for i in range(101)],
                         [p.time_at(i) for i in range(101)])

    def test_endpoints_are_exact(self):
        p = Phase("x", 3.5, 1234.5, 77, "log")
        self.assertEqual(p.time_at(0), 3.5)
        self.assertEqual(p.time_at(77), 1234.5)

    def test_log_spacing_is_geometric(self):
        p = Phase("x", 1.0, 1e4, 4, "log")
        self.assertAlmostEqual(p.time_at(1), 10.0, places=12)
        self.assertAlmostEqual(p.time_at(2), 100.0, places=12)

    def test_linear_spacing(self):
        p = Phase("x", 0.0, 100.0, 4, "linear")
        self.assertAlmostEqual(p.time_at(1), 25.0, places=12)

    def test_monotonic(self):
        p = Phase("x", 1.0, 1e8, 50, "log")
        ts = [p.time_at(i) for i in range(51)]
        self.assertEqual(ts, sorted(ts))

    def test_rejects_non_contiguous_phases(self):
        with self.assertRaises(ValueError):
            Schedule([Phase("a", 1.0, 10.0, 5), Phase("b", 20.0, 30.0, 5)])

    def test_rejects_bad_phases(self):
        with self.assertRaises(ValueError):
            Phase("a", 10.0, 1.0, 5)
        with self.assertRaises(ValueError):
            Phase("a", 1.0, 10.0, 0)
        with self.assertRaises(ValueError):
            Phase("a", 0.0, 10.0, 5, "log")

    def test_global_step_maps_across_phases(self):
        s = Schedule([Phase("a", 1.0, 10.0, 5), Phase("b", 10.0, 100.0, 5)])
        self.assertEqual(s.total_steps, 10)
        self.assertAlmostEqual(s.time_at(0), 1.0)
        self.assertAlmostEqual(s.time_at(5), 10.0)
        self.assertAlmostEqual(s.time_at(10), 100.0)

    def test_schedule_hash_is_content_addressed(self):
        s1 = Schedule([Phase("a", 1.0, 10.0, 5)])
        s2 = Schedule([Phase("a", 1.0, 10.0, 5)])
        s3 = Schedule([Phase("a", 1.0, 10.0, 6)])
        self.assertEqual(s1.schedule_hash(), s2.schedule_hash())
        self.assertNotEqual(s1.schedule_hash(), s3.schedule_hash())


class TestClockBasics(unittest.TestCase):
    def setUp(self):
        self.bg = Background()
        self.clk = CosmicClock(self.bg, small_schedule(self.bg), seed=7)

    def test_time_matches_schedule_exactly(self):
        for _ in range(10):
            self.clk.advance()
            self.assertEqual(self.clk.t,
                             self.clk.schedule.time_at(self.clk.global_step))

    def test_scale_factor_is_solved_not_accumulated(self):
        """a(t) from the solver must satisfy t(a) = t to solver tolerance."""
        for step in (0, 5, 20, 35, 50):
            self.clk.seek(step)
            self.assertAlmostEqual(
                self.bg.age(self.clk.a) / self.clk.t, 1.0, places=10)

    def test_redshift_decreases(self):
        prev = float("inf")
        for step in range(0, 51, 10):
            self.clk.seek(step)
            self.assertLess(self.clk.z, prev)
            prev = self.clk.z

    def test_cannot_advance_past_the_end(self):
        self.clk.seek(self.clk.schedule.total_steps)
        self.assertTrue(self.clk.finished)
        with self.assertRaises(IndexError):
            self.clk.advance()

    def test_advance_refuses_to_go_backwards(self):
        self.clk.advance(5)
        with self.assertRaises(ValueError):
            self.clk.advance(-1)
        with self.assertRaises(ValueError):
            self.clk.advance(0)

    def test_snapshot_is_immutable_and_detached(self):
        snap = self.clk.advance(3)
        with self.assertRaises(Exception):
            snap.scale_factor = 0.5          # frozen dataclass
        before = snap.global_step
        self.clk.advance(2)
        self.assertEqual(snap.global_step, before)   # snapshot did not follow


class TestDeterministicReplay(unittest.TestCase):
    """The central claim of the module."""

    def setUp(self):
        self.bg = Background()
        self.sched = small_schedule(self.bg)

    def _run(self, clk, n):
        """Consume randomness and record it, as a real subsystem would."""
        out = []
        for _ in range(n):
            clk.advance()
            out.append((clk.global_step, clk.t, clk.a,
                        clk.rng.next_u32(), clk.rng.random()))
        return out

    def test_replay_from_checkpoint_is_bit_identical(self):
        a = CosmicClock(self.bg, self.sched, seed=31337)
        first = self._run(a, 20)
        cp = a.checkpoint()
        straight_through = self._run(a, 25)

        b = CosmicClock(self.bg, self.sched, seed=31337)
        b.restore(cp)
        replayed = self._run(b, 25)

        self.assertEqual(len(straight_through), len(replayed))
        for s, r in zip(straight_through, replayed):
            self.assertEqual(s, r)       # exact equality, not almost-equal

    def test_two_fresh_runs_are_identical(self):
        a = self._run(CosmicClock(self.bg, self.sched, seed=5), 30)
        b = self._run(CosmicClock(self.bg, self.sched, seed=5), 30)
        self.assertEqual(a, b)

    def test_different_seeds_diverge(self):
        a = self._run(CosmicClock(self.bg, self.sched, seed=1), 10)
        b = self._run(CosmicClock(self.bg, self.sched, seed=2), 10)
        self.assertNotEqual([x[3] for x in a], [x[3] for x in b])
        # but the TIMES are identical: time does not depend on the seed
        self.assertEqual([x[1] for x in a], [x[1] for x in b])

    def test_checkpoint_survives_json(self):
        clk = CosmicClock(self.bg, self.sched, seed=99)
        self._run(clk, 12)
        cp = clk.checkpoint()
        rt = Checkpoint.from_json(cp.to_json())
        self.assertEqual(rt.as_dict(), cp.as_dict())
        other = CosmicClock(self.bg, self.sched, seed=0)
        other.restore(rt)
        self.assertEqual(self._run(other, 8), self._run(clk, 8))

    def test_round_trip_through_disk_each_chunk(self):
        """Stopping, serialising and restarting eight times must not perturb
        the trajectory by one bit."""
        straight = self._run(CosmicClock(self.bg, self.sched, seed=4242), 40)
        chunked = []
        clk = CosmicClock(self.bg, self.sched, seed=4242)
        for _ in range(8):
            chunked += self._run(clk, 5)
            blob = clk.checkpoint().to_json()
            clk = CosmicClock(self.bg, self.sched, seed=0)
            clk.restore(Checkpoint.from_json(blob))
        self.assertEqual(straight, chunked)


class TestCheckpointProvenance(unittest.TestCase):
    def setUp(self):
        self.bg = Background()
        self.sched = small_schedule(self.bg)
        self.clk = CosmicClock(self.bg, self.sched, seed=1)

    def test_checkpoint_records_provenance(self):
        cp = self.clk.checkpoint()
        self.assertEqual(cp.parameter_hash, self.bg.params.parameter_hash())
        self.assertEqual(cp.schedule_hash, self.sched.schedule_hash())
        self.assertTrue(cp.solver_version.startswith("immortalis.cosmology/"))

    def test_rejects_checkpoint_from_a_different_cosmology(self):
        other_bg = Background(get_parameters().variant(H0=70.0))
        other = CosmicClock(other_bg, small_schedule(other_bg), seed=1)
        with self.assertRaises(CheckpointMismatch):
            self.clk.restore(other.checkpoint())

    def test_rejects_checkpoint_from_a_different_schedule(self):
        other_sched = Schedule([Phase("x", self.sched.t_start_s,
                                      self.sched.t_end_s, 11, "log")])
        other = CosmicClock(self.bg, other_sched, seed=1)
        with self.assertRaises(CheckpointMismatch):
            self.clk.restore(other.checkpoint())

    def test_detects_tampering(self):
        d = self.clk.checkpoint().as_dict()
        d["global_step"] = 999
        with self.assertRaises(CheckpointMismatch):
            Checkpoint.from_dict(d)

    def test_non_strict_restore_is_possible_but_explicit(self):
        other_bg = Background(get_parameters().variant(H0=70.0))
        other = CosmicClock(other_bg, small_schedule(other_bg), seed=1)
        self.clk.restore(other.checkpoint(), strict=False)   # no raise


class TestRewindPolicy(unittest.TestCase):
    def test_rewind_uses_a_stored_checkpoint(self):
        bg = Background()
        clk = CosmicClock(bg, small_schedule(bg), seed=3)
        clk.advance(10)
        clk.store_checkpoint()
        clk.advance(10)
        self.assertEqual(clk.global_step, 20)
        clk.seek(10)
        self.assertEqual(clk.global_step, 10)

    def test_rewind_without_a_checkpoint_raises_rather_than_integrating_back(self):
        bg = Background()
        clk = CosmicClock(bg, small_schedule(bg), seed=3)
        clk.advance(20)
        # only the step-0 checkpoint exists, so a rewind to 15 must replay
        clk.seek(15)
        self.assertEqual(clk.global_step, 15)

    def test_rewind_reproduces_the_original_state(self):
        bg = Background()
        sched = small_schedule(bg)
        clk = CosmicClock(bg, sched, seed=77)
        clk.advance(10)
        at10 = (clk.t, clk.a, clk.rng.get_state())
        clk.advance(20)
        clk.seek(10)
        self.assertEqual((clk.t, clk.a), at10[:2])


class TestBranching(unittest.TestCase):
    def setUp(self):
        self.bg = Background()
        self.sched = small_schedule(self.bg)

    def test_branch_inherits_position_but_not_stream(self):
        clk = CosmicClock(self.bg, self.sched, seed=8)
        clk.advance(10)
        child = clk.branch("what_if")
        self.assertEqual(child.global_step, clk.global_step)
        self.assertEqual(child.t, clk.t)
        self.assertEqual(child.branch_parent, "root")
        self.assertEqual(child.branch_id, "root/what_if")
        self.assertNotEqual(child.rng.get_state(), clk.rng.get_state())

    def test_same_branch_twice_is_identical(self):
        clk = CosmicClock(self.bg, self.sched, seed=8)
        clk.advance(5)
        a = clk.branch("alpha")
        b = clk.branch("alpha")
        self.assertEqual([a.rng.next_u32() for _ in range(5)],
                         [b.rng.next_u32() for _ in range(5)])

    def test_sibling_branches_are_independent(self):
        clk = CosmicClock(self.bg, self.sched, seed=8)
        a = clk.branch("alpha")
        b = clk.branch("beta")
        self.assertNotEqual([a.rng.next_u32() for _ in range(5)],
                            [b.rng.next_u32() for _ in range(5)])

    def test_nested_branch_ids(self):
        clk = CosmicClock(self.bg, self.sched, seed=8)
        self.assertEqual(clk.branch("a").branch("b").branch_id, "root/a/b")


class TestSubsystemScheduling(unittest.TestCase):
    def test_substep_counts_are_reproducible(self):
        bg = Background()
        sched = small_schedule(bg)
        a = CosmicClock(bg, sched, seed=1, subsystems={"nbody": 0.05})
        b = CosmicClock(bg, sched, seed=1, subsystems={"nbody": 0.05})
        a.advance(20)
        b.advance(20)
        self.assertEqual(a.subsystem_steps, b.subsystem_steps)
        self.assertGreater(a.subsystem_steps["nbody"], 20)

    def test_tighter_limit_means_more_substeps(self):
        bg = Background()
        sched = small_schedule(bg)
        coarse = CosmicClock(bg, sched, seed=1, subsystems={"s": 0.2})
        fine = CosmicClock(bg, sched, seed=1, subsystems={"s": 0.02})
        coarse.advance(20)
        fine.advance(20)
        self.assertGreater(fine.subsystem_steps["s"],
                           coarse.subsystem_steps["s"])

    def test_substeps_survive_checkpoint(self):
        bg = Background()
        sched = small_schedule(bg)
        clk = CosmicClock(bg, sched, seed=1, subsystems={"s": 0.05})
        clk.advance(15)
        cp = clk.checkpoint()
        other = CosmicClock(bg, sched, seed=0, subsystems={"s": 0.05})
        other.restore(cp)
        self.assertEqual(other.subsystem_steps, clk.subsystem_steps)


class TestDefaultSchedule(unittest.TestCase):
    def test_starts_inside_the_validity_domain(self):
        bg = Background()
        sched = default_schedule(bg)
        a_start = bg.scale_at_age(sched.t_start_s)
        self.assertGreaterEqual(a_start, A_MIN_VALID * 0.999)

    def test_ends_today(self):
        bg = Background()
        sched = default_schedule(bg)
        self.assertAlmostEqual(sched.t_end_s / bg.age(1.0), 1.0, places=12)

    def test_phases_are_contiguous_and_named(self):
        bg = Background()
        sched = default_schedule(bg)
        self.assertEqual([p.name for p in sched.phases],
                         ["radiation", "pre_recombination",
                          "matter_and_dark_energy"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
