function [lam_q,w_q] = gauss_duffy_tetrahedron(n)
    % Gauss-Duffy rule on a tetrahedron.
    % Gauss-Legendre (gauss01) on [0,1]^3 mapped by the Duffy transform.
    % lam_q: barycentric coordinates; w_q: weights.
    XW = gauss01(n); u = XW(:,1); wu = XW(:,2);
    [U1,U2,U3] = ndgrid(u,u,u);
    [W1,W2,W3] = ndgrid(wu,wu,wu);
    L2 = U1(:); L3 = (1-U1(:)).*U2(:); L4 = (1-U1(:)).*(1-U2(:)).*U3(:);
    lam_q = [1-L2-L3-L4,L2,L3,L4];
    w_q = 6*W1(:).*W2(:).*W3(:).*(1-U1(:)).^2 .*(1-U2(:));
end
