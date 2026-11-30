# 2^{O(n/log log n)} from B0

B0 gives, for every k >= 1, T_M(n) <= C_k 2^{n/k}. Choose k = floor(log2 log2 n).
Then T_M(n) <= C_k 2^{n / log2 log2 n}, so T_M(n) = 2^{O(n/log log n)}. This class
is contained in 2^{o(n)}, and g(n) = 2^{n/log2 log2 log2 n} is in 2^{o(n)} with
f = o(g) for every f in 2^{O(n/log log n)}, so it strictly improves B0: level 1.
