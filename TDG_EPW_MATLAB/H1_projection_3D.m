% H1 projection of three Helmholtz solutions (spherical wave j_5 Y_5^3, edge singularity
% J_{5/2}, fundamental solution) onto P propagative (PPW) or evanescent (EPW) plane
% waves on a tetrahedron: relative H1_kappa error versus P, and plots of the solutions
% and of the pointwise errors for the largest P. Requires the folder lib.
clear; clc; addpath(genpath(fullfile(fileparts(mfilename('fullpath')),'lib')));

% Parameters
k = 8;                              % wavenumber
epsil = 1e-14;                      % relative SVD truncation threshold
oversampling = 1.1;                 % P_test = ceil(oversampling*P_trial) test waves
P_vec = 3.^(0:8);                   % numbers of trial waves
quad_opts.n_gauss = 10;             % quadrature: 8^lev sub-tetrahedra, n_gauss^3 nodes each,
quad_opts.lev_min = 1;              % lev = smallest level >= lev_min such that there are
quad_opts.nodes_per_wavelength = 7; % at least nodes_per_wavelength Gauss nodes per shortest
                                    % wavelength of the rhs integrands along every edge

vtx = [0,0,0;2,0,0;0,1,0;.5,.5,1];  % tetrahedron K
x_c = mean(vtx,1);                  % center of the waves

% Exact solutions (j_5 Y_5^3 centered at a vertex, J_{5/2} around one edge, source
% of the fundamental solution at distance lambda/2 from a face)
edge_axis = (vtx(2,:)-vtx(1,:))/norm(vtx(2,:)-vtx(1,:));
e1 = vtx(3,:)-vtx(1,:); e1 = e1-(e1*edge_axis.')*edge_axis; e1 = e1/norm(e1);
e2 = vtx(4,:)-vtx(1,:); e2 = e2-(e2*edge_axis.')*edge_axis-(e2*e1.')*e1; e2 = e2/norm(e2);
face_vtx = vtx([1,2,4],:);      
face_normal = cross(face_vtx(2,:)-face_vtx(1,:),face_vtx(3,:)-face_vtx(1,:));
face_normal = face_normal/norm(face_normal);
if face_normal*(mean(face_vtx,1)-x_c).'<0, face_normal = -face_normal; end
x_s = mean(face_vtx,1)+(pi/k)*face_normal;
cases = struct(...
    'label',{'$j_5 Y_5^3$ (spherical wave)','$J_{5/2}$ (edge singularity)','Fundamental solution'},...
    'type',{'spherical','edge','fundamental'},...
    'nu',{NaN,2.5,NaN},...
    'x_0',{vtx(1,:),(vtx(1,:)+vtx(2,:))/2,[]},...
    'e1',{[],e1,[]},...
    'e2',{[],e2,[]},...
    'x_s',{[],[],x_s});
nc = numel(cases); nP = numel(P_vec);

P_prop = (k*max(pdist(vtx)))^2; % P <= P_prop: all the "EPWs" are propagative

% Projection  
err_PPW = zeros(nP,nc); err_EPW = zeros(nP,nc);
for iP = 1:nP
    P_trial = P_vec(iP);     
    tic;
    [proj_ppw,err_PPW(iP,:)] = h1_projection(P_trial,false,k,vtx,x_c,oversampling,epsil,cases,quad_opts);
    if ceil(oversampling*P_trial)<=P_prop
        proj_epw = proj_ppw; err_EPW(iP,:) = err_PPW(iP,:);
    else
        [proj_epw,err_EPW(iP,:)] = h1_projection(P_trial,true,k,vtx,x_c,oversampling,epsil,cases,quad_opts);
    end
    fprintf('P = %4d | relative H1_kappa error PPW: %s| EPW: %s| %.1f s\n',P_trial,...
        sprintf('%.2e ',err_PPW(iP,:)),sprintf('%.2e ',err_EPW(iP,:)),toc);
end

% Plots
plot_solutions_and_errors(cases,proj_ppw,proj_epw,vtx,x_c,k);
plot_convergence_cases(cases,P_vec,err_PPW,err_EPW);

%% H1 PROJECTION  
function [proj,err] = h1_projection(P_trial,is_epw,k,vtx,x_c,oversampling,epsil,cases,quad_opts)
    % Regularized projection of all the cases onto P_trial waves. proj.coef: coefficients
    % (one column per case), proj.d: trial directions, proj.a: their normalizations;
    % err: relative H1_kappa errors (one per case).
    P_test = ceil(oversampling*P_trial); diam = max(pdist(vtx));
    [d_tr,a_tr] = epw_directions_3d(P_trial,k,vtx-x_c,is_epw,diam);
    [d_te,a_te] = epw_directions_3d(P_test,k,vtx-x_c,is_epw,diam);

    A = gram_matrix(vtx-x_c,d_tr,a_tr,d_te,a_te,k,quad_opts.n_gauss).*(1+conj(d_te)*d_tr.');

    zeta_max = 1; if is_epw, zeta_max = max(1,2*sqrt(P_test/4)/(k*diam)); end
    phase = 2*pi*quad_opts.n_gauss/quad_opts.nodes_per_wavelength;
    lev = max(quad_opts.lev_min,ceil(log2(diam*k*(zeta_max+1)/phase)));
    b = quad_tetrahedron(@(Xq)rhs_integrand(Xq,cases,k,x_c,d_te,a_te),vtx,quad_opts.n_gauss,lev);
    b = reshape(b,P_test,numel(cases));

    [U,S,V] = truncated_svd(A,epsil);      
    coef = V*((U'*b)./S);

    e2 = quad_tetrahedron(@(Xq)error_integrand(Xq,cases,k,x_c,coef,d_tr,a_tr),vtx,quad_opts.n_gauss,lev);
    nc = numel(cases); err = sqrt(real(e2(1:nc))./real(e2(nc+1:end))).';

    proj = struct('coef',coef,'d',d_tr,'a',a_tr);
end

function integrand = rhs_integrand(Xq,cases,k,x_c,d_te,a_te)
    % u conj(phi_q) + k^-2 grad u.conj(grad phi_q) = (u - (1i/k) grad u.conj(d_q)) conj(phi_q)
    % for every case and test wave q (P_test columns per case)
    conj_phi = exp(-1i*k*((Xq-x_c)*d_te')-a_te.');
    [u,ux,uy,uz] = exact_solutions(Xq,cases,k);
    P_test = size(d_te,1);
    integrand = zeros(size(Xq,1),numel(cases)*P_test);
    for j = 1:numel(cases)
        integrand(:,(j-1)*P_test+(1:P_test)) = conj_phi.*...
            (u(:,j)-(1i/k)*(ux(:,j)*d_te(:,1)'+uy(:,j)*d_te(:,2)'+uz(:,j)*d_te(:,3)'));
    end
end

function integrand = error_integrand(Xq,cases,k,x_c,coef,d,a)
    % [ |u - u_h|^2 + k^-2 |grad(u - u_h)|^2 , |u|^2 + k^-2 |grad u|^2 ]
    [u,ux,uy,uz] = exact_solutions(Xq,cases,k);
    [uh,uhx,uhy,uhz] = eval_waves(Xq,x_c,coef,d,a,k);
    integrand = [abs(u-uh).^2+k^-2*(abs(ux-uhx).^2+abs(uy-uhy).^2+abs(uz-uhz).^2),...
                 abs(u).^2+k^-2*(abs(ux).^2+abs(uy).^2+abs(uz).^2)];
end

function [uh,uhx,uhy,uhz] = eval_waves(Xq,x_c,coef,d,a,k)
    % u_h = sum_l coef_l exp(1i*k*d_l.(x - x_c) - a_l) and its gradient
    Phi = exp(1i*k*((Xq-x_c)*d.')-a.');
    uh = Phi*coef;
    uhx = Phi*(1i*k*d(:,1).*coef);       
    uhy = Phi*(1i*k*d(:,2).*coef);
    uhz = Phi*(1i*k*d(:,3).*coef);   
end

%% EXACT SOLUTIONS
function [u,ux,uy,uz] = exact_solutions(Xq,cases,k)
    % Values and gradients at the points Xq, one column per case
    n_pts = size(Xq,1);
    u = zeros(n_pts,numel(cases)); ux = u; uy = u; uz = u;
    for j = 1:numel(cases)
        sol = cases(j);    
        switch sol.type
            case 'fundamental' % exp(1i k r)/(4 pi r)
                [u(:,j),grad_u] = fundamental_3d(Xq,k,sol.x_s);
                ux(:,j) = grad_u(:,1); uy(:,j) = grad_u(:,2); uz(:,j) = grad_u(:,3);

            case 'spherical' % j_5(k r) Y_5^3
                x_rel = Xq-sol.x_0; rx = x_rel(:,1); ry = x_rel(:,2); rz = x_rel(:,3);
                r = vecnorm(x_rel,2,2); kr = k*r;
                j5 = sph_j(5,kr); dj5 = sph_j(4,kr)-(6./kr).*j5;
                x_iy = rx+1i*ry; r2 = r.^2;
                Q = x_iy.^3.*(9*rz.^2-r2); Y = Q./r.^5;
                u(:,j) = j5.*Y; u(r==0,j) = 0;
                grad_Q = [x_iy.^2.*(3*(9*rz.^2-r2)-2*rx.*x_iy),...
                          x_iy.^2.*(3i*(9*rz.^2-r2)-2*ry.*x_iy),...
                          16*rz.*x_iy.^3];
                grad_Y = grad_Q./r.^5-5*Q.*x_rel./r.^7;
                grad_u = (k*dj5.*Y).*x_rel./r+j5.*grad_Y; grad_u(r==0,:) = 0;
                ux(:,j) = grad_u(:,1); uy(:,j) = grad_u(:,2); uz(:,j) = grad_u(:,3);

            case 'edge' % J_nu(k r) exp(1i nu theta) around the edge
                x_rel = Xq-sol.x_0; x_e1 = x_rel*sol.e1.'; x_e2 = x_rel*sol.e2.';
                r = hypot(x_e1,x_e2); r2 = r.^2;
                e_th = exp(1i*sol.nu*atan2(x_e2,x_e1));
                u(:,j) = bessel_J(sol.nu,k*r).*e_th;
                u_r = k/2*(bessel_J(sol.nu-1,k*r)-bessel_J(sol.nu+1,k*r)).*e_th;
                u_th = 1i*sol.nu*u(:,j);   
                grad_e1 = (x_e1.*r.*u_r-x_e2.*u_th)./r2; grad_e1(r==0) = 0;
                grad_e2 = (x_e2.*r.*u_r+x_e1.*u_th)./r2; grad_e2(r==0) = 0;
                ux(:,j) = grad_e1*sol.e1(1)+grad_e2*sol.e2(1);
                uy(:,j) = grad_e1*sol.e1(2)+grad_e2*sol.e2(2);
                uz(:,j) = grad_e1*sol.e1(3)+grad_e2*sol.e2(3);
        end
    end
end

%% GRAM MATRIX
function S = gram_matrix(vtx_shift,d_tr,a_tr,d_te,a_te,k,n_gauss)
    % S = int_K phi_p conj(phi_q) in closed form, 500 trial waves at a time. With y = x - x_c,
    % phi_p conj(phi_q) = exp(W.y - a_qp), W = 1i k (d_tr_p - conj(d_te_q)), a_qp = a_te_q + a_tr_p; 
    % s: values of W.y - a_qp at the vertices.
    geom = tetrahedron_geometry(vtx_shift,n_gauss);
    P_test = size(d_te,1); P_trial = size(d_tr,1);
    S = zeros(P_test,P_trial);
    for first = 1:5e+2:P_trial % trial waves per block
        cols = first:min(first+5e+2-1,P_trial);
        W = 1i*k*cat(3,d_tr(cols,1).'-conj(d_te(:,1)),...
                       d_tr(cols,2).'-conj(d_te(:,2)),...
                       d_tr(cols,3).'-conj(d_te(:,3)));
        W = reshape(W,[],3);
        a_qp = repmat(a_te,numel(cols),1)+kron(a_tr(cols),ones(P_test,1));
        s = W*vtx_shift.'-a_qp;    
        S(:,cols) = reshape(int_exp_tetrahedron(W,s,a_qp,geom),P_test,numel(cols));
    end
end

function I = int_exp_tetrahedron(W,s,a_qp,geom)
    % int_K exp(W.y - a_qp) for every row W; s: values s_v of W.y - a_qp at the vertices.
    % Since div(W exp(W.y)) = (W.W) exp(W.y), int_K exp(W.y - a_qp) = sum_F (W.n_F)/(W.W) int_F exp(W.y - a_qp) dS.
    % If the s_v differ by at most 1 from their mean the integrand is almost constant: Gauss-Duffy rule on K.
    n_rows = size(W,1); I = zeros(n_rows,1); s_mean = sum(s,2)/4;

    % Almost constant integrand: quadrature
    quasi_const = max(abs(s-repmat(s_mean,1,4)),[],2)<=1;
    if any(quasi_const)
        I(quasi_const) = geom.vol*quad_exp(W(quasi_const,:),a_qp(quasi_const),geom.y_q,geom.w_q);
    end

    % General case: sum over the faces
    general = ~quasi_const;  
    W_g = W(general,:); s_g = s(general,:); a_g = a_qp(general); WW = sum(W_g.^2,2);
    face_sum = zeros(nnz(general),1);
    for f = 1:4
        face_sum = face_sum+(W_g*geom.face(f).n.')./WW.*int_exp_face(W_g,s_g,a_g,geom.face(f));
    end
    I(general) = face_sum;
end

function I = int_exp_face(W,s,a_qp,face)
    % int_F exp(W.y - a_qp) dS for every row W; s: values s_v of W.y - a_qp at the vertices of K.
    % With W_F = W - (W.n)n the part of W tangent to F, div_F(W_F exp(W.y)) = (W_F.W_F) exp(W.y), so
    % int_F exp(W.y - a_qp) dS = sum_e (W_F.m_e)/(W_F.W_F) |e| int_0^1 exp(s_v + t(s_v' - s_v)) dt,
    % m_e the outward conormal of the edge e = [v,v']. If the s_v of F differ by at most 1
    % from their mean the integrand is almost constant: Gauss-Duffy rule on F.
    n_rows = size(W,1); I = zeros(n_rows,1);  s_F = reshape(s(:,face.v),n_rows,3); s_mean = sum(s_F,2)/3;
    
    % Almost constant integrand: quadrature
    quasi_const = max(abs(s_F-repmat(s_mean,1,3)),[],2)<=1;
    if any(quasi_const)  
        I(quasi_const) = face.area*quad_exp(W(quasi_const,:),a_qp(quasi_const),face.y_q,face.w_q);
    end

    % General case: sum over the edges
    general = ~quasi_const;
    W_F = W(general,:)-(W(general,:)*face.n.')*face.n; W_FW_F = sum(W_F.^2,2);
    edge_sum = zeros(nnz(general),1);
    for e = 1:3
        ed = face.edge(e);
        H = exp_edge_integral(s(general,ed.v),s(general,ed.v_next));
        edge_sum = edge_sum+(W_F*ed.m.')./W_FW_F*ed.len.*H;
    end
    I(general) = edge_sum;
end

function I = quad_exp(W,a_qp,y_q,w_q)
    I = zeros(size(W,1),1);
    for first = 1:2e+3:size(W,1) % rows per block
        rows = first:min(first+2e+3-1,size(W,1));
        I(rows) = exp(W(rows,:)*y_q.'-a_qp(rows))*w_q;
    end
end

function geom = tetrahedron_geometry(vtx,n_gauss)
    % Geometry of K and Gauss-Duffy rules on K and on its faces. geom.vol: volume,
    % geom.y_q, geom.w_q: nodes and weights on K; for every face f, geom.face(f).v: local
    % vertices, .area, .n: outward unit normal, .y_q, .w_q: nodes and weights on the face,
    % .edge(e): edges, with .v, .v_next: local vertices, .len: length, .m: outward conormal
    geom.vol = abs(det(vtx(2:4,:)-vtx(1,:)))/6;
    [lam_q,geom.w_q] = gauss_duffy_tetrahedron(n_gauss); geom.y_q = lam_q*vtx;
    [lam_q2,w_q2] = gauss_duffy_triangle(n_gauss);
    center = mean(vtx,1);
    face_loc = [2,3,4;1,4,3;1,2,4;1,3,2];
    edge_loc = [1,2,3;2,3,1;3,1,2]; % local vertices (v,v_next) of each edge and opposite vertex
    for f = 1:4
        face_vtx = vtx(face_loc(f,:),:);
        normal = cross(face_vtx(2,:)-face_vtx(1,:),face_vtx(3,:)-face_vtx(1,:));
        geom.face(f).v = face_loc(f,:);
        geom.face(f).area = norm(normal)/2;
        normal = normal/norm(normal);
        if normal*(face_vtx(1,:)-center).'<0, normal = -normal; end
        geom.face(f).n = normal;
        geom.face(f).y_q = lam_q2*face_vtx; geom.face(f).w_q = w_q2;
        for e = 1:3
            x_v = face_vtx(edge_loc(e,1),:); x_v_next = face_vtx(edge_loc(e,2),:);
            x_opp = face_vtx(edge_loc(e,3),:);
            m = cross(x_v_next-x_v,normal); m = m/norm(m);
            if m*(x_opp-x_v).'>0, m = -m; end
            geom.face(f).edge(e) = struct('v',face_loc(f,edge_loc(e,1)),'v_next',face_loc(f,edge_loc(e,2)),...
                'len',norm(x_v_next-x_v),'m',m);
        end
    end
end

%% QUADRATURE ON THE TETRAHEDRON
function I = quad_tetrahedron(f,vtx,n_gauss,lev)
    % int_K f on 8^lev sub-tetrahedra with an n_gauss^3 Gauss-Duffy rule on each
    [lam_q,w_q] = gauss_duffy_tetrahedron(n_gauss);
    sub_tet = reshape(vtx,4,3,1);
    for l = 1:lev, sub_tet = refine_tetrahedra(sub_tet); end
    nq = numel(w_q); n_sub = size(sub_tet,3);
    bs = max(1,floor(1e+3/nq)); % sub-tetrahedra per block
    I = 0;
    for first = 1:bs:n_sub
        blk = sub_tet(:,:,first:min(first+bs-1,n_sub)); n_blk = size(blk,3);
        Xq = lam_q*reshape(blk(:,1,:),4,n_blk);
        Yq = lam_q*reshape(blk(:,2,:),4,n_blk);
        Zq = lam_q*reshape(blk(:,3,:),4,n_blk);
        edge1 = blk(2,:,:)-blk(1,:,:); edge2 = blk(3,:,:)-blk(1,:,:); edge3 = blk(4,:,:)-blk(1,:,:);
        vol_sub = abs(edge1(1,1,:).*(edge2(1,2,:).*edge3(1,3,:)-edge2(1,3,:).*edge3(1,2,:))...
                     -edge1(1,2,:).*(edge2(1,1,:).*edge3(1,3,:)-edge2(1,3,:).*edge3(1,1,:))...
                     +edge1(1,3,:).*(edge2(1,1,:).*edge3(1,2,:)-edge2(1,2,:).*edge3(1,1,:)))/6;
        w = w_q(:)*reshape(vol_sub,1,n_blk);
        I = I+f([Xq(:),Yq(:),Zq(:)]).'*w(:);
    end
end

%% FIGURE
function plot_solutions_and_errors(cases,proj_ppw,proj_epw,vtx,x_c,k)
    % 3x3 figure (one column per case): real part of the solution and pointwise errors
    % for PPW and EPW at the largest P
    [s1,s2] = meshgrid(linspace(0,1,150));
    inside = s1(:)+s2(:)<=1;
    bary = [s1(inside),s2(inside),1-s1(inside)-s2(inside)];
    tri = delaunay(bary(:,1),bary(:,2));
    face_loc = [2,3,4;1,3,4;1,2,4;1,2,3];
    pts = []; faces = [];
    for f = 1:4
        faces = [faces;tri+size(pts,1)]; pts = [pts;bary*vtx(face_loc(f,:),:)];
    end
    n_pts = size(pts,1); nc = numel(cases);
    u = zeros(n_pts,nc); u_ppw = u; u_epw = u;
    for first = 1:5e+3:n_pts % blocks of points
        idx = first:min(first+5e+3-1,n_pts);
        u(idx,:) = exact_solutions(pts(idx,:),cases,k);
        u_ppw(idx,:) = eval_waves(pts(idx,:),x_c,proj_ppw.coef,proj_ppw.d,proj_ppw.a,k);
        u_epw(idx,:) = eval_waves(pts(idx,:),x_c,proj_epw.coef,proj_epw.d,proj_epw.a,k);
    end
    plot_vals = {real(u),abs(u_ppw-u),abs(u_epw-u)};
    err_titles = {'Error PPW','Error EPW'};
    
    figure; tiledlayout(3,3);
    for i_row = 1:3
        for i_case = 1:nc
            ax = nexttile;
            patch('Vertices',pts,'Faces',faces,'FaceVertexCData',plot_vals{i_row}(:,i_case),...
                'FaceColor','interp','EdgeColor','none');
            view(3); axis equal tight off; colorbar;
            if i_row==1
                title(cases(i_case).label,'Interpreter','latex');
            else
                vals = plot_vals{i_row}(:,i_case); vals = vals(vals>0);
                colormap(ax,'hot'); set(ax,'ColorScale','log');
                clim([min(vals),max(vals)]);
                title(err_titles{i_row-1},'Interpreter','latex');
            end
        end
    end
end
