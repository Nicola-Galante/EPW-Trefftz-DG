function D = uwvf_local_matrix(elem,d_te,d_tr,a_te,a_tr,k,quad)
    % Local matrix D: D(l,m) = int_dK 1/(2i k) gamma_-^K phi_m conj(gamma_-^K phi_l).
    % Test waves (d_te, a_te), trial waves (d_tr, a_tr), center elem.c;
    % elem.faces(f).V, .n; quad is the triangle rule used by face_integral.
    D = zeros(size(d_te,1),size(d_tr,1));
    for F = elem.faces.' 
        G_te = -1i*k*(d_te*F.n.'+1); G_tr = -1i*k*(d_tr*F.n.'+1);
        D = D+(conj(G_te)*G_tr.').*face_integral(F.V,F.n,d_te,d_tr,elem.c,elem.c,a_te,a_tr,k,quad)/(2i*k);
    end
end
 