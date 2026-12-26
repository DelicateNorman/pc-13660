# PC-13660 development and checks

## Literature and status on December 26, 2026

The [live question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013660/) uses zero mean velocity and allows bounded vorticity with no uniform bound. The contribution index and GitHub searches did not locate a previous solution for PC-13660. Related [proposal 8708](https://github.com/OpenRSI-Foundation/physics-commons/issues/8708) concerns amplification of distance to the entire translation orbit. It cites a recent preprint important to this question. None of its proposed sharper orbital bounds is used here.

* Read the original individual stability discussion in Elgindi, [arXiv:2307.12290v2](https://arxiv.org/abs/2307.12290v2), following Theorem 1.3, and [arXiv:2511.16254v2](https://arxiv.org/abs/2511.16254v2), §4.3.
* [Wang, Zhu and Zuo, arXiv:2612.33924v1](https://arxiv.org/abs/2612.33924v1), posted December 21, 2026 at 03:26:49 UTC. The current and v1 PDF files had the same SHA-256, 20fb060079733032c0ca01dfed91f5cbc8bb95b64a66494204ea286240b3b54e. Theorem 1.4 treats both amplitudes nonzero. Checked the velocity convention, the direction of the waves, their first-shell projection and the equal-amplitude limiting argument against §5. Remark 1.5 and §5.4 leave the fixed shear open. The results here do not require the traveling-wave existence proof or the preprint's quantitative orbital bounds.
* Additional arXiv searches on shear states, Lyapunov stability for Euler and first Laplacian eigenstates returned this preprint among the newest matches. The searches do not establish exhaustive priority.

## Development

The first question was whether a different exact traveling wave could move the phase of a shear. The mean-zero vorticity flux has a periodic potential in a moving steady frame, so the two components of the frame velocity can be treated separately. Keeping the transverse stream term in that potential is necessary for unbounded parallel speeds. Comparing values on entire graphs permits an $L^2$ neighborhood, with no control of vorticity derivatives. A periodic test function obtained from a clipped potential gives the error estimate and also a time-averaged variant.

A separate approach uses the area between homologous material curves on a cylinder. This gives the cost at the initial or final time, without a gradient hypothesis in between. For unequal amplitudes the second graph is shifted in the weaker phase. The amplitude estimates use the Lipschitz extension of the fourth moment on the first shell, so they do not require any uniform bound on the actual fourth moment.

To treat bounded data directly, compare the final first projection pulled back along the flow to the initial reference. This continuous error has small $L^2$ norm even when the vorticity has no pointwise values on a vertical line. Large values at obligatory intersections force horizontal separation of initially close particles. A degree minus one phase smoothed in a single thin strip attains the exponents for passive transport with all scalar distributions and energies conserved. Its prescribed velocity is not the velocity given by Euler inversion.

## Independent checks and scope

For the gradient lower bound one can also avoid interpolation. On a positive fraction of longitudes where phase movement gives an order-one change, both residuals have squared line integrals bounded by a constant times the squared initial distance, by Markov. At an intersection at least one residual must have a fixed positive absolute value. Within a segment of length a constant times the squared distance that residual must drop to half that size. Hölder gives (1) directly, since the derivative of the discarded shell in the vertical direction is small. The residual involved can vary by longitude. At least half the selected longitudes use the same endpoint.

For (7), check the special solution of the divergence constraint $w=W$, $P=(c_x\cos x,b c_y\cos y)$. Its exact periodic potential is $W^2/2+c_y\sin x-b c_x\sin y$. Reversing the correction sign fails the divergence test. A horizontal constant velocity violates the zero-mean hypothesis and would invalidate the graph argument. The numerical graph check uses compositions of shears with folds and also tests precisely this failure.

The exact script checks Fourier coefficients, powers, conservative rational margins, correction signs and test-state identities. The second script uses quadrature on the phase transition intervals, checks the compensating mean displacement, checks separation when the two amplitudes are close, and measures the signed area of folded graphs. The smooth transport and graph tests are examples. They provide no numerical proof of Lyapunov stability or instability.
