function j = sph_j(n,z)
    % Power series for z < n + 1/2, upward recurrence from j_0, j_1 otherwise.
    j = zeros(size(z));
    small = z<n+0.5;
    z_small = z(small);
    term = z_small.^n/prod(1:2:2*n+1);
    series = term;
    for m = 1:40
        term = term.*(-z_small.^2/2)/(m*(2*n+2*m+1));
        series = series+term;
    end
    j(small) = series;
    z_big = z(~small);
    j_prev = sin(z_big)./z_big; % j_0
    if n==0  
        j(~small) = j_prev;
        return
    end
    j_curr = sin(z_big)./z_big.^2-cos(z_big)./z_big; % j_1
    for l = 1:n-1
        j_next = (2*l+1)./z_big.*j_curr-j_prev;
        j_prev = j_curr; j_curr = j_next;
    end
    j(~small) = j_curr;
end
