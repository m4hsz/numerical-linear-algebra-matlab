function [c] = cond2_potencias(A, v0, e)
    lambda_max=potencias(A, v0, e);
    lambda_min_inv=potencias_inversas(A, v0, e);
    c = abs(lambda_max)*abs(lambda_min_inv);
    fprintf('cond2(A) ≈ %.6e\n', c);
end