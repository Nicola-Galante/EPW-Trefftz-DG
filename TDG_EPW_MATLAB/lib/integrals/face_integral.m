function I = face_integral(face_vtx,normal,d_te,d_tr,c_te,c_tr,a_te,a_tr,k,quad)
    % Integrals of products of plane waves on a planar convex polygon, in closed form:
    % I(q,p) = int_F exp(s(x)) dS, with s(x) = W.x + s_0, W = 1i k (d_tr_p - conj(d_te_q)),
    % s_0 = 1i k (conj(d_te_q).c_te - d_tr_p.c_tr) - a_te_q - a_tr_p (test wave q:
    % direction d_te_q, center c_te, normalization a_te_q; trial wave p: d_tr_p, 
    % c_tr, a_tr_p). F has vertices face_vtx and unit normal n (normal). 
    % With W_F = W - (W.n) n, one has div_F(conj(W_F) exp(s)) = |W_F|^2 exp(s), so
    % I = sum_{e = [v,v']} (conj(W_F).m_e)/|W_F|^2 |e| int_0^1 exp(s_v + t(s_v' - s_v)) dt,
    % with s_v = s(x_v), and m_e the outward conormal of the edge e.  
    % If the vertex values s_v differ by at most 1 from their mean (e.g. if W_F = 0)
    % the integrand is almost constant: rule quad (gauss_duffy_triangle) on the triangles of F.
    n_vtx = size(face_vtx,1); s = cell(1,n_vtx); 
    W = {1i*k*(d_tr(:,1).'-conj(d_te(:,1))),1i*k*(d_tr(:,2).'-conj(d_te(:,2))),1i*k*(d_tr(:,3).'-conj(d_te(:,3)))};
    for v = 1:n_vtx
        s{v} = conj(1i*k*(d_te*(face_vtx(v,:)-c_te).')-a_te)+(1i*k*(d_tr*(face_vtx(v,:)-c_tr).')-a_tr).';
    end
    s_mean = s{1}; for v = 2:n_vtx, s_mean = s_mean+s{v}; end; s_mean = s_mean/n_vtx;
    dev = abs(s{1}-s_mean); for v = 2:n_vtx, dev = max(dev,abs(s{v}-s_mean)); end
    quasi_const = dev<=1; I = zeros(size(s_mean));

    % Almost constant integrand: quadrature on the triangles (x_1, x_t, x_t+1) 
    if any(quasi_const(:))
        s_1 = s{1}(quasi_const);
        Wx = W{1}(quasi_const); Wy = W{2}(quasi_const); Wz = W{3}(quasi_const);
        I_qc = zeros(numel(s_1),1);
        for it = 2:n_vtx-1
            tri_vtx = face_vtx([1,it,it+1],:);
            area = norm(cross(tri_vtx(2,:)-tri_vtx(1,:),tri_vtx(3,:)-tri_vtx(1,:)))/2;
            y_q = quad.lam*tri_vtx-face_vtx(1,:);
            for first = 1:2e+3:numel(s_1) % pairs of waves per block   
                idx = first:min(first+2e+3-1,numel(s_1));
                E = exp(s_1(idx)+Wx(idx)*y_q(:,1).'+Wy(idx)*y_q(:,2).'+Wz(idx)*y_q(:,3).'); % s = s_1 + W.(x - x_1)
                I_qc(idx) = I_qc(idx)+area*(E*quad.w(:));
            end
        end
        I(quasi_const) = I_qc;
    end

    % General case: sum over the edges 
    general = ~quasi_const;
    Wn = W{1}(general)*normal(1)+W{2}(general)*normal(2)+W{3}(general)*normal(3);
    W_F = {W{1}(general)-Wn*normal(1),W{2}(general)-Wn*normal(2),W{3}(general)-Wn*normal(3)};
    W_F2 = abs(W_F{1}).^2+abs(W_F{2}).^2+abs(W_F{3}).^2;
    edge_sum = zeros(size(W_F2));
    for v = 1:n_vtx
        v_next = mod(v,n_vtx)+1;
        edge_len = norm(face_vtx(v_next,:)-face_vtx(v,:));
        m_e = cross((face_vtx(v_next,:)-face_vtx(v,:))/edge_len,normal);
        H = exp_edge_integral(s{v}(general),s{v_next}(general));
        edge_sum = edge_sum+(conj(W_F{1})*m_e(1)+conj(W_F{2})*m_e(2)+conj(W_F{3})*m_e(3))./W_F2*edge_len.*H;
    end
    I(general) = edge_sum;
end
