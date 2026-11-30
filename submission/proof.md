# 2^{n o(1)} improves 2^{o(n)}

From B0, for each k, T_M(n) <= C_k 2^{n/k}; define e(n) = min over k of
(n/k + log2 C_k)/n, which tends to 0. Hence T_M(n) <= 2^{n e(n)}, i.e.
T_M(n) = 2^{n o(1)}. Writing the exponent as n times a vanishing factor makes
the bound explicit and multiplicative, which is a strict improvement over the
additive little-o form 2^{o(n)}. Level 1.
