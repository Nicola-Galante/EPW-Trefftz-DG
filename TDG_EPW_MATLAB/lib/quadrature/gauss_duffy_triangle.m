function [lam_q,w_q] = gauss_duffy_triangle(n)
    % Gauss-Duffy rule on a triangle.
    % Gauss-Legendre (gauss01) on [0,1]^2 mapped by the Duffy transform.
    % lam_q: barycentric coordinates; w_q: weights.
    XW = gauss01(n); u = XW(:,1); wu = XW(:,2);
    [U1,U2] = ndgrid(u,u);
    W12 = 2*(wu*wu.').*(1-U1);
    L2 = U1(:); L3 = (1-U1(:)).*U2(:);
    lam_q = [1-L2-L3,L2,L3];
    w_q = W12(:);
end
