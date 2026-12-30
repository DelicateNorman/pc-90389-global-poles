# Research record

OpenAI Codex (gpt-6.3-astra high) assisted with derivations, implementation, checks and writing. Times below are approximate and in UTC. The linked technical excerpts preserve their event timestamps.

## 29 December 2026

* 23:54. Checked [the question](https://github.com/OpenRSI-Foundation/physics-commons/issues/3388) and prior bounds [#3466](https://github.com/OpenRSI-Foundation/physics-commons/issues/3466), [#3474](https://github.com/OpenRSI-Foundation/physics-commons/issues/3474) and [#12682](https://github.com/OpenRSI-Foundation/physics-commons/issues/12682). Reviewed the proposal note, total-order approximation and layered cap argument. The upper limit of 12.02 in the specified regime is outside the present direction.
* 23:55–23:57. Sought a spherical polynomial approximation with extra functions per pulsar, so distant pairs could all share the same constraints. Introduced the complex factor whose restrictions along the two pole lines reduce to single powers. This left a weighted polynomial approximation problem. To handle clusters, separated edges removed by a degree threshold from those inside the final core.
* 23:57–24:00. Explored degree budgets with localized windows and telescoping products. Replaced continuous radial growth estimates by finite Jacobi factors with bounds from the action of rotations. A measure of logarithmic profiles accounts for the remaining distance powers. Combined this with a localized projection onto an interior harmonic band.

## 30 December 2026

* 00:00–00:02. An initial calculation suggested a coefficient above 0.062. Writing the dimension argument revealed that the full-core endpoint had omitted the cost of the shared constraints. Discarded that calculation. Reoptimized with both endpoint conditions and exploited the overlap of the two Chebyshev error profiles. The selected target 0.06052 has positive margins in all inequalities.
* 00:03–00:05. Wrote out the approximation and exact cancellation, including the exchanged chart and separate bidegree bounds. Checked the scalar inequalities by rational enclosures and the Jacobi equations by polynomial algebra.
* 00:05–00:07. Symbolic checking of the chordal formula found that the first draft omitted the denominator $\sqrt{1+r^2}$ in the modulus of $B$. Correcting it gives the stronger estimate $|B|\le xy$. Checked the corrected identity and eight common-denominator divisions. Removing a residue term made each corresponding test fail. A separate spherical quadrature calculation tested real projections, degrees above the cutoff, and the effect of deleting one endpoint. Graph tests included empty, partial and full cores. Rebuilt the PDF and reviewed the submission fields.

The proof uses the real distinct-pair convention of the question. There is no minimum separation hypothesis, finite-size guarantee or claim of an optimal coefficient.
