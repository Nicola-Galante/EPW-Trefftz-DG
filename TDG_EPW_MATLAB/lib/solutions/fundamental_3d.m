function [u,grad_u] = fundamental_3d(x,k,x_s)
    % u = exp(1i k r)/(4 pi r) and its gradient
    % grad u = u (1i k - 1/r) (x - x_s)/r, where r = |x - x_s|.
    x_rel = x-x_s;
    r = vecnorm(x_rel,2,2);
    u = exp(1i*k*r)./(4*pi*r);
    if nargout>1, grad_u = (u.*(1i*k-1./r)./r).*x_rel; end
end
