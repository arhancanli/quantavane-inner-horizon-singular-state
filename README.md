# The state of a massive scalar field is singular at the inner horizon of every subextremal Reissner–Nordström–de Sitter black hole, also where the mean energy flux vanishes

**Arhan Canli** (Quantavane). Preprint, version 1.0, 31 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
A charged black hole has a second horizon in its interior. For a positive cosmological constant the mean energy flux of a quantum field (minimal stress tensor) grows there like C/V², where V is the distance to the horizon along an infalling light ray. This was found by Stefan Hollands, Robert Wald and Jochen Zahn. The number C does not depend on the state of the field, but it depends on the hole, and computations show that it changes sign. Is the state regular at the holes with C = 0?

## The results
The field is a free scalar field with mass m > 0. The hole is any subextremal Reissner–Nordström–de Sitter hole with charge Q ≠ 0. A Hadamard state is a state that is regular in the exterior, inside the hole up to the inner horizon, beyond the cosmological horizon, and across the event horizon and the cosmological horizon.

1. **The state is singular for every hole (Theorem 1).** Take two points of the inner horizon on the same sphere. For all but finitely many angles between them the two-point function of every Hadamard state has no limit there. So the state has no Hadamard extension across the inner horizon, whatever the metric is behind it, and also if C = 0.
2. **C = 0 does occur (Theorem 3).** For m² = 2Λ/3 (the mass term of conformal coupling), and for m² in an interval around this value, there is a charge with C = 0 if ΛM² is small.
3. **An exact formula (Theorem 4).** For m² = 0 and m² = 2Λ/3 the coefficient of each mode is n_l = τ_l [(A_l + B_l) coth(πω/κ_c) − coth(πω/κ_−)], with the transmission probability τ_l of the exterior and the squared coefficients A_l, B_l of the interior. For general m² the formula contains two monodromy traces. For m² = 2Λ/3 it gives C > 0 whenever κ_− ≤ κ_c.
4. **The mode coefficients (Theorem 5).** For every real m² and all large l the function n_l(ω) does not vanish identically. This is the step that gives result 1.
5. **Holes that settle down (Theorem 6).** Result 1 also holds for spherically symmetric space-times that only approach such a hole, in the class of the [companion paper](https://github.com/arhancanli/quantavane-inner-horizon-back-reaction).
6. **Λ = 0 (Theorem 7).** The mode coefficients do not vanish identically. This is not a statement on a state.

## What was known
- **Announced:** Hollands, Wald and Zahn ([1912.06047](https://arxiv.org/abs/1912.06047), Section 7) write that a Hadamard state cannot be extended beyond the inner horizon even if the stress tensor is less singular, and that they will argue for this elsewhere. Their statement covers more space-times than ours. We did not find the argument in print. The criterion that every n_l has to vanish is also in their paper.
- **Conjectured:** Benito A. Juárez-Aubry ([2305.01617](https://arxiv.org/abs/2305.01617), Conjecture 3): generically a Hadamard state has no Hadamard extension beyond a Cauchy horizon.
- **Seen numerically:** Christiane Klein and Jochen Zahn ([2311.06068](https://arxiv.org/abs/2311.06068)) found, for one value of Λ, that the correlations of the flux do not vanish at a charge where the mean flux does. This is also in Klein's dissertation (Leipzig 2023). Their quantity, at equal V, is not proved to be different from zero here.
- **A condition for each mode:** Kyriakos Papadodimas, Suvrat Raju and Pushkal Shrivastava ([1910.02992](https://arxiv.org/abs/1910.02992)).
- **Zeros of the mean flux:** numerically by Noa Zilberman, Adam Levi and Amos Ori ([1906.11303](https://arxiv.org/abs/1906.11303)), by Hollands, Klein and Zahn ([2006.10991](https://arxiv.org/abs/2006.10991)), and others.
- **An argument from entanglement:** Hong Zhe Chen ([2404.10810](https://arxiv.org/abs/2404.10810)).

More references are in the paper. The search for earlier work was limited. We make no claim of priority.

## What is not shown
- Rotating holes. For Λ = 0 there is no statement on a state.
- Charged fields, particles with spin, interactions.
- Which local observable diverges when C = 0. It is shown that one in a list does.
- At the zeros of result 2 the singularity is weak.
- What replaces the inner horizon. Nothing is said on whether the past always determines the future.

The proofs use two of our earlier preprints, [quantavane-quantum-cauchy-horizon](https://github.com/arhancanli/quantavane-quantum-cauchy-horizon) and, for result 5 and one estimate, the companion paper.

## Programs
The proofs are by hand. Two programs without common code test the formulas and numbers, not the estimates. Each check has a control, a wrong variant that it has to reject.

- `programs/check_series.py` (mpmath): power series, 34 and more digits for the formulas, 25 digits for the mean flux; about 3 minutes.
- `programs/check_ode.py` (numpy, scipy): differential equations in double precision; about 1 minute.

Python 3.9 or newer.

    cd programs
    ./run_and_check.sh python3 check_series.py
    ./run_and_check.sh python3 check_ode.py

Each ends with the line `RESULT ALL CHECKS PASSED`.

AI tools were used for assistance in all parts of this work. The author takes responsibility for the content.

## Licence
Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
