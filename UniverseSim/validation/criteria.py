"""Engineering decisions for the next limited experiment. Fractional L2.

These bounds describe the intended range for this release. They are not
observational confidence intervals, nor generic cosmology standards.
"""
LIMITS={
    "input_max": 5.e-6,        # absolute in normalized units or relative for large p
    "mass": 1.e-10,           # Immortalis
    "bulk": 1.e-8,            # maximum drift of combined mean a*v in km/s
    "cfl": .45,
    "motion": .50,            # maximum distance per step, in cells
    "linear_density": .01,    # two-species, continuum solution on long waves
    "pilot_density": .01,     # RAMSES, modes with 0 < |m| <= 2
    "pilot_velocity": .02,
    "pilot_pressure": .05,    # relative to the perturbation
    "forcing_density": .02,   # gas-only seed, both gas and induced cold modes
    "forcing_velocity": .05,
    "forcing_pressure": .02,
    "pilot_time": .005,       # density change when refining the time step
    "cosmo_density": .03,     # per long-wave band, external and refinement tests
    "cosmo_velocity": .05,
    "cosmo_time": .005
}
