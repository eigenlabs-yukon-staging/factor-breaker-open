# Baseline B0: 2^{o(n)}, level 0

This is exactly the admitted literature theorem B0 in protected baseline.md
(Rudich and Rousseau, 2610.00600v1), with its pinned source and input/model
convention: one machine M computing Nat.minFac on every natural input, every
stack alphabet finite, and for every k >= 1 a constant C_k with
T_M(n) <= C_k 2^{floor(n/k)}. That is the class 2^{o(n)}.

It strictly improves O(2^n): 2^{o(n)} is contained in O(2^n) (k = 1), and the
witness g(n) = 2^n satisfies f = o(g)
for every f in 2^{o(n)}, since f(n) <= C_k 2^{n/k} gives f(n)/2^n -> 0.
This entry claims level 0 because it is B0; it is not an advance.
