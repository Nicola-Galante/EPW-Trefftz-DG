function H = exp_edge_integral(s0,s1)
    % H = int_0^1 exp(s0 + t (s1 - s0)) dt.
    exp0 = exp(s0); exp1 = exp(s1); z = s1-s0;
    H = (exp1-exp0)./z;
    small_z = abs(z)<0.5; 
    ratio = expm1(z(small_z))./z(small_z); ratio(z(small_z)==0) = 1;
    H(small_z) = exp0(small_z).*ratio;
end
