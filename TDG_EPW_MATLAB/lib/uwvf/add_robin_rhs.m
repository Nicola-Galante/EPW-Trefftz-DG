function b = add_robin_rhs(b,F,d_te,a_te,c_K,k,data,quad,lev)
    % Adds to b the UWVF rhs of the impedance face F:
    % b(l) += int_F 1/(2i k) g conj(gamma_+^K phi_l). 
    P_test = size(d_te,1);
    [Xq,w] = polygon_rule(F.V,quad,lev);
    [u,grad_u] = data(Xq); 
    g = grad_u*F.n.'-1i*k*u;
    G_te = 1i*k*(d_te*F.n.'-1); 
    bs = max(1,floor(5e+5/P_test)); % quadrature nodes per block   
    for first = 1:bs:numel(w)
        idx = first:min(first+bs-1,numel(w));
        Phi = exp(1i*k*((Xq(idx,:)-c_K)*d_te.')-a_te.');
        b = b+conj(G_te).*(Phi'*(w(idx).*g(idx)))/(2i*k);
    end
end
