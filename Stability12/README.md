# Local stability at a fixed reference cutoff of 0.12/ℓ₁₁

Start with pages 1–2 of the [stability derivation](Review.pdf). Pages 3–7 derive the five bounds. Page 8 proves existence and the energy bound. Pages 9–10 complete the sector checks. Page 11 states the model assumptions. This is a local test of the projected static potential. All inputs are included.

## Reproduce

Use Python 3.12. From this directory run

~~~sh
python3 -m venv .venv
.venv/bin/python -m pip install python-flint==0.9.0
.venv/bin/python code/check.py
~~~

On Windows use .venv\Scripts\python.exe. Installation requires access to the public dependency. The check itself reads only local files. The default recomputes the 1,557,006 winding representatives and bounds the omitted tail. To cache the winding moments for a repeat run, change into `code/` and run `python winding.py`, then `python check.py --cached`. Leave Python assertions enabled. Success prints “PASS: five bounds, displacement, energy, neutral sectors and wall.” Compare with expected.txt. The last printed figures may differ by platform. The assertions use interval or exact arithmetic except for the numerical test in identities.py.

## Which fields enter this test?

The test only needs a specified starting point near the minimum. The residual force there is part of the calculation. Use the lengths and shears in [winding.py](code/winding.py) throughout, including W/ℓ₁₁ = 93.2368359. Equation [(4.25)](../.paper-cache/main.pdf#page=35 "eq:minimum-numericalpoint") quotes W/ℓ₁₁ ≃ 93.2368. Keep the more precise trial coordinates here when reproducing §5.1. Changing the winding data alone would make them inconsistent with the mode calculation. The winding sum here has its own cutoff of 4200 and tail estimate.

The columns of [scales371.txt](code/scales371.txt) specify units and directions for small changes in the seven log lengths, three shears and wall amplitude, in that order. The first column varies the wall amplitude alone. The numerical bounds depend on this choice of coordinates. The existence of the minimum is independent of that choice. [means.py](code/means.py) checks the determinant, the sizes of the map and the homogeneous curvature in these coordinates. No eigenvalue or force is inferred from the choice of basis.

## Check the physics alongside the arithmetic

Read the five files in [notes](notes/) alongside the [stability derivation](Review.pdf).

1. Check the assumed localized action, metric and flux variations, and Bianchi endpoint term in Fields. Check the periods, the relative form and the source regulator against the intended model.
2. In Estimates, trace the first and second variations, the derivative bounds and the drift over the small ball. Confirm that the starting point and both radii lie in the same field units. The only rescaling input is code/scales371.txt. Its invertibility and the rescaled homogeneous curvature are checked afresh.
3. In Bounds, check the symmetry split, tensor cutoff, warp prescription and the metric, form and wall estimates. In Sectors and Projection, check the bundle sign on both lowest magnetic states, the charged gaps and flat directions.

code/check.py is the single entry point. A numerical pass checks the inequalities given the analytic estimates. Check the field identities, coverage of the gauge slice and the model data separately. No higher-derivative terms, separate kinetic calculation, or unprojected boundary equations are included.
