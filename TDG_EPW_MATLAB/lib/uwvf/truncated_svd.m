function [U,s,V,r] = truncated_svd(A,epsil)
    % Truncated SVD of A, keeping the r singular values s >= epsil*s_1.
    [U,Sigma,V] = svd(A,'econ');
    s = diag(Sigma);
    r = nnz(s>=epsil*s(1));
    U = U(:,1:r); V = V(:,1:r); s = s(1:r);
end
 