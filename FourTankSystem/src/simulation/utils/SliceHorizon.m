function out = SliceHorizon(sig, k, Npred, dim)
    if size(sig, 2) == 1
        out = sig(:);
    else
        idx = min(k:(k+Npred-1), size(sig, 2));
        out = reshape(sig(:, idx), [], 1);
    end
    assert(numel(out) == dim || numel(out) == dim*Npred, ...
           'Reference signal dimension mismatch.');
end