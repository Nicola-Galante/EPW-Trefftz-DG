function [d,a] = epw_directions_3d(P,k,vtx_shift,evanescent,diam)
    % Directions and normalizations of P plane waves in 3D. vtx_shift:
    % vertices of the element minus the center of the waves.
    % EPW (evanescent = true): zeta from the Sobol points, L = sqrt(P/4);
    % PPW (evanescent = false): zeta = 1, eta = 0. 
    sobol = net(sobolset(4),P).'; % z_p in (0,1)^4
 
    theta_1 = acos(2*sobol(1,:)-1);
    theta_2 = 2*pi*sobol(2,:);    
    psi = 2*pi*sobol(3,:);        
    zeta = ones(1,P);
    if evanescent 
        L = sqrt(P/4);
        zeta = max(1,2*L/(k*diam)*sqrt(sobol(4,:)));
    end
    
    p = [sin(theta_1).*cos(theta_2);sin(theta_1).*sin(theta_2);cos(theta_1)];
    e = cos(psi).*[cos(theta_1).*cos(theta_2);cos(theta_1).*sin(theta_2);-sin(theta_1)]...
        +sin(psi).*[-sin(theta_2);cos(theta_2);zeros(1,P)];
    eta = sqrt(zeta.^2-1);

    d = (zeta.*p+1i*eta.*e).';
    a = max(-k*(vtx_shift*imag(d).'),[],1).';
end
