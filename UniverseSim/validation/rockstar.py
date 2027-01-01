"""A second search for small clumps: the public program Rockstar (Behroozi, Wechsler & Wu 2013,
arXiv:1110.4372) on the particles of a run. To build it:

    git clone https://bitbucket.org/gfcstanford/rockstar.git SOURCE
    git -C SOURCE checkout 36ce9eea36eeda4c333acf56f8bb0d40ff0df2a1
    python -m validation.rockstar SOURCE PROGRAM

Files of the format TIPSY are left out, because they need a library (rpc) that is often missing.
"""
import argparse
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

REVISION = "36ce9eea36eeda4c333acf56f8bb0d40ff0df2a1"
# what the rest of the program wants from io/io_tipsy.c
LEFT_OUT = {
    "rpc/types.h": "typedef struct NoXDR XDR;\n", "rpc/xdr.h": '#include "types.h"\n',
    "tipsy.c": '#include <stdio.h>\n#include <stdint.h>\n#include <stdlib.h>\n#include "particle.h"\n'
               "void load_particles_tipsy(char *f, struct particle **p, int64_t *n) { (void)p; (void)n; fprintf(stderr, \"no TIPSY: %s\\n\", f); exit(1); }\n"}


def build(source, program):
    """Compile a clone of Rockstar."""
    source, program = Path(source).resolve(), Path(program).resolve()
    text = (source / "Makefile").read_text(encoding="utf8")
    flags, files = (re.search(rf"^{name}\s*=(.*)$", text, re.M).group(1).split() for name in ("CFLAGS", "CFILES"))
    with TemporaryDirectory() as folder:
        for name, words in LEFT_OUT.items():
            (Path(folder) / name).parent.mkdir(exist_ok=True)
            (Path(folder) / name).write_text(words, encoding="utf8", newline="\n")
        subprocess.run(["gcc", *flags, "-O3", "-std=c99", "-w", "-I.", f"-I{folder}", "main.c", *(f for f in files if f != "io/io_tipsy.c"),
                        str(Path(folder) / "tipsy.c"), "-o", str(program), "-lm", "-rdynamic"], cwd=source, check=True)
    return program


def find(program, x, v, particle, soft, h, om, length, a=1.0):
    """What Rockstar finds among particles of one mass.

    x, v : places [Mpc, comoving] and speeds [km/s], not across the edge of the box. particle : suns, soft : Mpc.
    Returns x [Mpc], bound particles n, mass [suns] within 200 times the critical density, top [km/s] and at [kpc]"""
    with TemporaryDirectory() as folder:
        folder = Path(folder)
        with open(folder / "particles", "w", encoding="utf8", newline="\n") as f:
            for i in range(0, x.shape[1], 100000):
                block = np.concatenate([x[:, i:i + 100000] * h, v[:, i:i + 100000]]).T
                f.write("".join("%.7f %.7f %.7f %.3f %.3f %.3f %d\n" % (*row, i + j) for j, row in enumerate(block)))
        about = dict(FILE_FORMAT='"ASCII"', PARTICLE_MASS=repr(float(particle * h)), SCALE_NOW=a, h0=h, Ol=1.0 - om, Om=om, BOX_SIZE=length * h, FORCE_RES=soft * h,
                     MASS_DEFINITION='"200c"', OUTPUT_FORMAT='"ASCII"', OUTBASE=f'"{folder.as_posix()}"', MIN_HALO_OUTPUT_SIZE=20)
        (folder / "settings").write_text("".join(f"{k} = {v}\n" for k, v in about.items()), encoding="utf8", newline="\n")
        subprocess.run([str(Path(program).resolve()), "-c", "settings", "particles"], cwd=folder, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        with open(folder / "halos_0.0.ascii", encoding="utf8") as f:
            names = f.readline().lstrip("#").split()
            rows = np.loadtxt(f, ndmin=2)
    of = {n: rows[:, k] for k, n in enumerate(names)}
    return dict(x=np.array([of[n] for n in "xyz"]) / h, n=of["mbound_200c"] / h / particle, mass=of["m200c"] / h, top=of["vmax"], at=a * of["rvmax"] / h)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("source", type=Path)
    p.add_argument("program", type=Path)
    print(build(**vars(p.parse_args())))
