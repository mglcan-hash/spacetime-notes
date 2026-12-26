# Two tests of a spacetime hypothesis

Miguel Canada proposed the physical questions. ChatGPT formulated the models, generated the code, prepared the figures and drafted the English and French texts. These are exploratory working papers awaiting independent review. No observations were fitted.

* [Cosmology](Cosmology.pdf) examines a fixed volume yield and a persistent negative-pressure component. In the adopted history the stellar supply can account for at most 25.78% of the reference target. This conditional bound does not apply to all accretion models. See Eq. (6).
* [Elasticity](Elasticity.pdf) derives the interaction of nonoverlapping sources. A gradient term produces an attractive Yukawa law for fixed sources of like sign. It does not derive gravity or matter from first principles. See Eq. (5).

## Reproduce from this directory

Use Python 3 with the dependencies in requirements.txt, then run

    python cosmology.py
    python elasticity.py
    python check.py

The scripts generate the tables and figures locally. Run without Python optimization for the assertions.

histoire.csv samples the redshift history every 0.01 from 0 to 10. C and W are defined in Eq. (3), m and X use the present critical density, and the final column gives H relative to the reference. resultats.csv compares the analytical force ratio to quadrature using 24 and 160 nodes per axis, followed by absolute error and the exterior trace residuals at steps 0.01 and 0.005. Run check.py after both simulations for a second integration method and a finite-difference potential check.

## Questions for readers

Does the fixed stellar clock in Eq. (6) miss an additional physical reservoir in specific models? How would changing the source ensemble alter the sign of Eq. (5)? Please identify assumptions, references or reproducible counterexamples when suggesting corrections.
