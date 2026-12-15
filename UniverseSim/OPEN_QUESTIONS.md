# Open questions · UniverseSim 8.5 development

These questions concern numerical evidence. The [older research questions](history/8.4/OPEN_QUESTIONS.md) retain their original version context.

| Question | Evidence so far | What could distinguish the explanations? |
|---|---|---|
| Why does the shortest band fail? | At 20–40 Mpc the worst 128³ density difference between engines is 1.786%, while the 64³ → 128³ change reaches 8.131% locally. [Three-seed comparison](runs/extended_128.json) | [Matched sampling controls](REFINEMENT.md) leave a substantial difference at fixed particle count. Isolate the gravity calculation from gas transport on the same states. |
| Does the shared second-order coefficient bias the two species? | The [pmwd comparison](runs/lpt_check.json) isolates the pressureless one-fluid contribution. Changing the common coefficient tests only one approximation. | Compare with a separate two-fluid second-order solution and vary the start epoch at fixed target amplitudes. |
| Which growth rates belong in the Newtonian initial conditions? | [CLASS and CAMB](runs/transfer_check.json) agree under the sampled transfer criteria. The comparison uses synchronous-gauge transfers. The largest-mode issue in historical Q11 remains open. | Compare consistent velocity and density conventions on successively larger boxes. Keep the effects of gauge choice and neutrino evolution separate. |
| Why does pressure vary so strongly? | The [late cold study](runs/cold_volume_64.json) found a factor of about 62.74 in final mean pressure when halving the RAMSES Courant factor at 64³. The [plane controls](runs/plane_controls.json) include rejected outputs. | Record the onset of entropy production relative to collapse. Refine space and time independently and compare integrated pressure and width with [moving layers](runs/layer_check.json). |
| Can the numerical results be repeated on another platform? | The [Windows test log](TESTS_85.txt) and [native comparison](runs/parity.json) cover one build environment. | Repeat the reduced checks and a small matched case on a second platform. Report floating-point deviations separately from checksum changes. |

The [roadmap](ROADMAP.md) lists the next experiments. A passing unit suite alone cannot resolve these questions.
