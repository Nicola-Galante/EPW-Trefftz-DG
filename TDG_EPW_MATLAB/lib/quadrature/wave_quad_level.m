function lev = wave_quad_level(d,diam,k,phase_max,lev_min)
    % Refinement level of the composite rules for the rhs integrands:
    % the smallest lev >= lev_min such that the sides of the sub-elements,
    % at most diam/2^lev long, have at least nodes_per_wavelength
    % Gauss nodes per shortest wavelength of the rhs integrands
    % (phase_max = 2*pi*p_gauss/nodes_per_wavelength). 
    zeta_max = max(vecnorm(real(d),2,2));
    lev = max(lev_min,ceil(log2(diam*k*(zeta_max+1)/phase_max)));
end