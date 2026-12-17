function J = bessel_J(nu,z)
    % Half-integer orders n + 1/2 (n >= 0) from the spherical Bessel
    % functions, J_{n+1/2}(z) = sqrt(2z/pi) j_n(z); otherwise besselj.
    n = nu-1/2;
    if n>=0 && n==round(n)
        J = sqrt(2*z/pi).*sph_j(n,z);
    else
        J = besselj(nu,z);
    end
end
