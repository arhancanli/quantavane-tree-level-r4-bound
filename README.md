# A rigorous tree-level upper bound on the R⁴ coefficient in ten dimensions

**Arhan Canli** (Quantavane). Preprint, version 1.2, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Proof with computer-verified parts, not formalised, not peer reviewed.

At weak coupling and with maximal supersymmetry, the first correction to ten-dimensional supergravity is the R⁴ term, with coefficient g₀. How large can it be in units of Newton's constant G and of the mass M of the lightest massive state?

**Theorem.** Assume positivity and two smeared dispersive sum rules. Then

g₀ M⁶/(8πG) ≤ 346547449091951/116396269322912 = 2.97730…

The type II string has 2ζ(3) = 2.404…

**What is assumed.** The sum rules are equations (3.37) and (3.41) of [arXiv 2102.08951](https://arxiv.org/abs/2102.08951), integrated against two fixed functions. Crossing symmetry, Regge boundedness, a limit s → 0 and the forward limit are behind them. All this is assumed, not proved.
The bound is a tree-level statement. It says nothing at finite Planck length.

**Credit, and what is new.** The method is due to Caron-Huot, Mazáč, Rastelli and Simmons-Duffin ([arXiv 2102.08951](https://arxiv.org/abs/2102.08951)), who found 3.000 with a numerical linear program. Albert, Knop and Rastelli ([arXiv 2406.12959](https://arxiv.org/abs/2406.12959), equation 3.24) found
the smaller numerical value 2.969.

The first proof of an upper bound for all masses and all even spins that we know is due to V. Dore ([7 December 2026](https://doi.org/10.5281/zenodo.24944450)): g₀ M⁶/(8πG) ≤ 14/3 in every dimension D ≥ 7, in Lean 4. A second paper by V. Dore ([8 December 2026](https://doi.org/10.5281/zenodo.24980705)) proves, also in Lean 4, g₀ M⁶/(8πG) ≤ (8/25)(4096√2 − 5781) = 3.7180… in every dimension D ≥ 10. The units are the same as here. For D = 10 the first paper also reports the value 2.97998; it is not among the Lean statements, and according to the paper the exact certificates cover the spins up to 256 and fourteen unbounded sectors.
M. Ruckman ([July 2026](https://github.com/mruckman1/gravitational-positivity-bounds)) has exact certificates with the value 3.0401 for the spins up to 120, conditional on positivity for larger spins.
New here is the constant 2.97730 for D = 10 with a complete proof: one explicit functional with rational coefficients that is positive for all masses m ≥ M and all even spins. If you know an earlier result of this kind, please open an issue and it will be credited.

**Is the type II string the largest possible value?** B. Chen ([17 December 2026](https://github.com/OpenRSI-Foundation/physics-commons/issues/2553)) claims that there are tree-level amplitudes in ten dimensions with g₀ slightly above the type II value, at the same mass M. If this is right, and if our assumptions hold for them, the best constant is larger than 2ζ(3) = 2.404…. We read the statement and did not check the proof.

**Version 1.2** (24 December 2026) adds the credit for the bound 3.7180, the work of Chen, and gives the name of V. Dore as in the bibliography of the second paper (version 1.1 had "D. Valentino"; Zenodo lists "Valentino, Dore"). The theorem, the proof and the programs are unchanged.

**Version 1.1** (23 December 2026) adds the credit to Dore and Ruckman. We found their works on 23 December 2026, after version 1.0 was public; version 1.0 said that we knew no earlier proof of this kind. The theorem, the proof and the programs are unchanged.

**Relation to our other paper.** [quantavane-r4-bootstrap-axioms](https://github.com/arhancanli/quantavane-r4-bootstrap-axioms) shows that crossing, analyticity and unitarity alone give no positive *lower* bound on the R⁴ coefficient in Planck units. Here we have an *upper* bound in units of the mass M, at weak coupling. Neither statement implies or contradicts the other.

## How the proof works
The functional is positive if a function G_J(x) is positive for all x = M²/m² in (0,1] and all even spins J. Let b = (2J+7)√x be the impact parameter.

| region | first program | second program |
|---|---|---|
| J ≤ 200, all x, and 202 ≤ J ≤ 500, b ≤ 200 | ball arithmetic | exact integers |
| J ≥ 502, b ≤ 200 | ball arithmetic | exact integers |
| J ≥ 202, b ≥ 200 | formulas proved in the paper, ball arithmetic | same formulas, interval arithmetic |

## Programs
The commands and running times are in [`programs/README.txt`](programs/README.txt). The functional is in [`programs/fun32_final.json`](programs/fun32_final.json). [The workflow "Checks"](https://github.com/arhancanli/quantavane-tree-level-r4-bound/actions/workflows/checks.yml) runs all programs
on a GitHub machine; a job passes only if the program ends without error and prints its positive result.

## Use of AI
AI tools were used for assistance in all parts of this work: finding and writing the proof, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.
Nobody outside the project has checked it yet.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
