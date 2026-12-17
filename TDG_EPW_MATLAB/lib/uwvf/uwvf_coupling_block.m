function C = uwvf_coupling_block(F,d_te,d_tr,c_te,c_tr,a_te,a_tr,k,quad)
    % Local matrix C on the interior face F between the element K of the test waves
    % (d_te, a_te, center c_te; n = n_K) and its neighbor K' (trial waves d_tr, a_tr, center c_tr):
    % C(l,m) = int_F 1/(2i k) gamma_-^K' phi_m conj(gamma_+^K phi_l).
    G_te = 1i*k*(d_te*F.n.'-1); G_tr = 1i*k*(d_tr*F.n.'-1); 
    C = (conj(G_te)*G_tr.').*face_integral(F.V,F.n,d_te,d_tr,c_te,c_tr,a_te,a_tr,k,quad)/(2i*k);
end
