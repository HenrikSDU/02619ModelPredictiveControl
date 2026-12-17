function Hk = markov(C, A, B, k)
    Hk = C * (A^(k - 1)) * B;
end
