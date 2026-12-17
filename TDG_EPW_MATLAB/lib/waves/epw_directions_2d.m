function [d,a] = epw_directions_2d(P,k,vtx_shift,evanescent,diam)
    % Directions and normalizations of P plane waves in 2D. vtx_shift:
    % vertices of the element minus the center of the waves.
    % EPW (evanescent = true): zeta from the Sobol points, L = P/4;
    % PPW (evanescent = false): zeta = 1, eta = 0. 
    sobol = net(sobolset(3),P).'; % z_p in (0,1)^3

    theta = 2*pi*sobol(1,:);
    psi = 2*(sobol(2,:)>=1/2)-1;
    zeta = ones(1,P);
    if evanescent 
        L = P/4;
        zeta = max(1,2*L/(k*diam)*sobol(3,:));
    end

    p = [cos(theta);sin(theta)];
    e = psi.*[-sin(theta);cos(theta)];
    eta = sqrt(zeta.^2-1);

    d = (zeta.*p+1i*eta.*e).';
    a = max(-k*(vtx_shift*imag(d).'),[],1).'; 
end
 