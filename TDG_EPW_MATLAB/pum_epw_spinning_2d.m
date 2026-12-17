% Partition of unity method (PUM) with propagative (PPW) or evanescent (EPW) plane
% waves in the annulus 1 < r < 2, for the spinning waves H^(1)_m(kappa r) exp(1i*m*theta),
% m = 5, 20 (Robin data from the exact solution): relative H1_kappa error versus the
% number P of waves per vertex, and plots for the largest P. Oversampled Petrov-Galerkin
% system solved by truncated SVD. Requires the folder lib.
clear; clc; addpath(genpath(fullfile(fileparts(mfilename('fullpath')),'lib')));
        
% Parameters
k = 15;                                % wavenumber kappa
m_vec = [5,20];                        % angular indices of the
r_in = 1; r_out = 2;                   % spinning waves annulus   
N_r = 4; N_th = 25;                    % mesh: nodes per radius and per circle 
P_vec = round(10.^(.75:.125:1.875));   % trial waves per vertex
oversampling = 2;                      % P_test = ceil(oversampling*P_trial) test waves  
epsil = 1e-14;                         % relative SVD truncation threshold
p_gauss = 10;                          % Gauss nodes per direction 
nodes_per_wavelength = 7;              % Gauss nodes per shortest wavelength of the rhs 
                                       % integrands along the subintervals of the boundary edges
   
% Mesh
[r_grid,th_grid] = meshgrid(linspace(r_in,r_out,N_r),2*pi*(0:N_th-1)/N_th);
vtx = [r_grid(:).*cos(th_grid(:)),r_grid(:).*sin(th_grid(:))]; elt = delaunay(vtx);
centroid = (vtx(elt(:,1),:)+vtx(elt(:,2),:)+vtx(elt(:,3),:))/3; % remove the hole  
elt = elt(hypot(centroid(:,1),centroid(:,2))>=r_in*cos(pi/N_th),:);
vtx1 = vtx(elt(:,1),:); vtx2 = vtx(elt(:,2),:); vtx3 = vtx(elt(:,3),:);
clockwise = (vtx2(:,1)-vtx1(:,1)).*(vtx3(:,2)-vtx1(:,2))...
    -(vtx2(:,2)-vtx1(:,2)).*(vtx3(:,1)-vtx1(:,1))<0;   
elt(clockwise,[2,3]) = elt(clockwise,[3,2]);   

TR = triangulation(elt,vtx); mesh = build_mesh(TR);
Nv = size(vtx,1); DOFs = Nv*P_vec;

figure('Color','w'); triplot(TR,'Color','k','LineWidth',1.2); axis equal tight off;

% Solutions and errors
names = {'PPW','EPW'}; nP = numel(P_vec); nm = numel(m_vec); err = nan(2,nP,nm);
phase_max = 2*pi*p_gauss/nodes_per_wavelength; 
prm = cell(1,nm); err_quad = cell(1,nm); norm2_u = zeros(1,nm);
for im = 1:nm
    m = m_vec(im);
    prm{im} = struct('k',k,'k_u',max(k,m/r_in),'ex',@(x)spinning_wave(x,k,m),...
                     'XW',gauss01(p_gauss),'phase_max',phase_max,'epsil',epsil);
    [prm{im}.quad.lam,prm{im}.quad.w] = gauss_duffy_triangle(p_gauss);
    [err_quad{im},norm2_u(im)] = error_quadrature(mesh,waves(P_vec(end),true,mesh,k),prm{im});   
end
              
% Matrix and SVD computation
sol_h_last = cell(2,nm);
for fam = 1:2
    for iP = 1:nP
        P_trial = P_vec(iP); P_test = ceil(oversampling*P_trial);
        W_te = waves(P_test,fam==2,mesh,k);
        if fam==2 && all(imag(cat(1,W_te.d{:}))==0,'all') % no EPWs: same as PPW   
            err(2,iP,:) = err(1,iP,:);
            if iP==nP, sol_h_last(2,:) = sol_h_last(1,:); end
            fprintf('%s, P = %3d | no EPWs in the test sets, same as PPW\n',names{fam},P_trial);
            continue
        end
        t0 = tic;
        W_tr = waves(P_trial,fam==2,mesh,k);
        A = assemble_matrix(W_tr,W_te,mesh,prm{1});    
        [U,S,V] = truncated_svd(full(A),epsil);
        for im = 1:nm 
            b = assemble_rhs(W_te,mesh,prm{im});
            sol_h = W_tr; sol_h.coef = reshape(V*((U'*b)./S),P_trial,Nv).';
            e2 = 0;
            for e = 1:size(elt,1)
                eq = err_quad{im}(e);
                [uh,grad_uh] = eval_uh(sol_h,mesh,e,eq.lam,k);
                e2 = e2+eq.w.'*(abs(eq.u-uh).^2+k^-2*sum(abs(eq.grad_u-grad_uh).^2,2));
            end  
            err(fam,iP,im) = sqrt(e2/norm2_u(im)); 
            if iP==nP, sol_h_last{fam,im} = sol_h; end
        end
        fprintf('%s, P = %3d | relative H1_kappa error m = %d: %.2e, m = %d: %.2e | %.1f s\n',...
            names{fam},P_trial,[m_vec;squeeze(err(fam,iP,:)).'],toc(t0));  
    end
end
                               
% Plots
for im = 1:nm
    figure;
    loglog(DOFs,err(1,:,im),'-o',DOFs,err(2,:,im),'-s','LineWidth',2,'MarkerSize',8); grid on;
    xlabel('Number of DOFs','Interpreter','latex','FontSize',14);
    ylabel('Relative $H^1_\kappa$-error','Interpreter','latex','FontSize',14);
    legend(names,'Interpreter','latex','FontSize',12,'Location','southwest');
    set(gca,'TickLabelInterpreter','latex','FontSize',13);
    title(sprintf('$m = %d$',m_vec(im)),'Interpreter','latex');    
    plot_fields(TR,mesh,sol_h_last(:,im).',prm{im});
end

%% WAVES   
function W = waves(P,epw,mesh,k)
    % P waves for every vertex n, centered at x_n and normalized on the support of N_n:
    % exp(1i*k*d_p.(x - x_n) - a_p). W.d{n}: directions, W.a{n}: normalizations
    Nv = size(mesh.vtx,1); 
    W.d = cell(Nv,1); W.a = cell(Nv,1);
    for n = 1:Nv    
        [W.d{n},W.a{n}] = epw_directions_2d(P,k,mesh.vtx(mesh.patch{n},:)-mesh.vtx(n,:),epw,mesh.diam(n));
    end
end

function s = wave_exp(W,n,pts,vtx,k) 
    % Exponents of the waves of vertex n at the points pts
    s = 1i*k*((pts-vtx(n,:))*W.d{n}.')-W.a{n}.'; 
end

function [u,grad_u] = spinning_wave(x,k,m)
    % u = H^(1)_m(k r) exp(1i*m*theta), grad u in Cartesian components
    r = hypot(x(:,1),x(:,2)); th = atan2(x(:,2),x(:,1));
    u = besselh(m,1,k*r).*exp(1i*m*th);
    u_r = k/2*(besselh(m-1,1,k*r)-besselh(m+1,1,k*r)).*exp(1i*m*th);
    u_th = 1i*m*u./r;
    grad_u = [u_r.*cos(th)-u_th.*sin(th),u_r.*sin(th)+u_th.*cos(th)];    
end   

%% PUM MATRIX AND RHS
% Volume entries int_T grad(N_j phi_p).conj(grad(N_i phi_q)) - k^2 N_j phi_p conj(N_i phi_q), for
% the trial waves phi_p of vertex j and the test waves phi_q of vertex i: int_T poly exp(s) in
% closed form, with s the exponent of phi_p conj(phi_q), s{v} its values at the vertices,
% and poly = c_ij N_i N_j + alpha N_j + beta N_i + c_0.

function A = assemble_matrix(W_tr,W_te,mesh,prm) 
    % Matrix for trial waves W_tr and test waves W_te
    k = prm.k; vtx = mesh.vtx; Nv = size(vtx,1);
    P_trial = size(W_tr.d{1},1); P_test = size(W_te.d{1},1);
    [row_idx,col_idx] = ndgrid(1:P_test,1:P_trial); blocks = {};
                      
    % Volume terms
    for e = 1:size(mesh.elt,1)
        vtx_id = mesh.elt(e,:); vtx_T = vtx(vtx_id,:);
        hat_coef = inv([ones(3,1),vtx_T]); gradN = hat_coef(2:3,:).';
        area = abs(det([vtx_T(2,:)-vtx_T(1,:);vtx_T(3,:)-vtx_T(1,:)]))/2;    
        for i = 1:3
            s_te = conj(wave_exp(W_te,vtx_id(i),vtx_T,vtx,k));
            conj_d_te = conj(W_te.d{vtx_id(i)});
            for j = 1:3
                s_tr = wave_exp(W_tr,vtx_id(j),vtx_T,vtx,k);
                d_tr = W_tr.d{vtx_id(j)};
                s = {s_te(1,:).'+s_tr(1,:),s_te(2,:).'+s_tr(2,:),s_te(3,:).'+s_tr(3,:)};
                c_ij = k^2*(conj_d_te*d_tr.'-1);
                alpha = 1i*k*(d_tr*gradN(i,:).').';
                beta = -1i*k*(conj_d_te*gradN(j,:).');
                c_0 = gradN(i,:)*gradN(j,:).'; 
                grad_s = {1i*k*(d_tr(:,1).'-conj_d_te(:,1)),1i*k*(d_tr(:,2).'-conj_d_te(:,2))};
                I = tri_int(c_ij,alpha,beta,c_0,i,j,gradN,grad_s,s,vtx_T,area,prm);
                blocks(end+1,:) = {(vtx_id(i)-1)*P_test+row_idx(:),(vtx_id(j)-1)*P_trial+col_idx(:),I(:)};
            end
        end
    end

    % Boundary terms -1i*k int N_j phi_p conj(N_i phi_q)
    for e = 1:size(mesh.bnd,1) 
        vtx_id = mesh.bnd(e,:); edge_vtx = vtx(vtx_id,:);
        edge_len = norm(edge_vtx(2,:)-edge_vtx(1,:));
        for i = 1:2
            s_te = conj(wave_exp(W_te,vtx_id(i),edge_vtx,vtx,k));    
            for j = 1:2     
                s_tr = wave_exp(W_tr,vtx_id(j),edge_vtx,vtx,k);
                [H0,H1,H2] = edge_moments(s_te(1,:).'+s_tr(1,:),s_te(2,:).'+s_tr(2,:),prm.XW);
                if i==1 && j==1, M = H0-2*H1+H2; elseif i~=j, M = H1-H2; else, M = H2; end
                blocks(end+1,:) = {(vtx_id(i)-1)*P_test+row_idx(:),(vtx_id(j)-1)*P_trial+col_idx(:),-1i*k*edge_len*M(:)};
            end
        end
    end
    A = sparse(cat(1,blocks{:,1}),cat(1,blocks{:,2}),cat(1,blocks{:,3}),Nv*P_test,Nv*P_trial); 
end
                       
function b = assemble_rhs(W_te,mesh,prm) 
    % Rhs int_dOmega g conj(N_i phi_q), g = dn u - 1i*k*u
    k = prm.k; vtx = mesh.vtx; XW = prm.XW;
    P_test = size(W_te.d{1},1); rows = @(n)(n-1)*P_test+(1:P_test); b = zeros(size(vtx,1)*P_test,1);
    for e = 1:size(mesh.bnd,1)
        vtx_id = mesh.bnd(e,:); edge_vtx = vtx(vtx_id,:);
        edge_len = norm(edge_vtx(2,:)-edge_vtx(1,:));
        zeta_max = max([vecnorm(real(W_te.d{vtx_id(1)}),2,2);vecnorm(real(W_te.d{vtx_id(2)}),2,2)]);
        n_sub = max(1,ceil(edge_len*(k*zeta_max+prm.k_u)/prm.phase_max));
        t = (XW(:,1)+(0:n_sub-1))/n_sub; t = t(:); w_t = repmat(XW(:,2),n_sub,1)/n_sub;
        Xq = edge_vtx(1,:)+t*(edge_vtx(2,:)-edge_vtx(1,:));     
        [u,grad_u] = prm.ex(Xq);
        g_w = w_t.*(grad_u*mesh.bnormal(e,:).'-1i*k*u);
        N_q = [1-t,t];
        for i = 1:2
            b(rows(vtx_id(i))) = b(rows(vtx_id(i)))+edge_len*(exp(wave_exp(W_te,vtx_id(i),Xq,vtx,k))'*(N_q(:,i).*g_w));
        end 
    end  
end

function I = tri_int(c_ij,alpha,beta,c_0,i,j,gradN,grad_s,s,vtx_T,area,prm)
    % int_T poly exp(s) for all the pairs of waves. With Z = conj(grad_s)/|grad_s|^2,
    % div(Z f exp(s)) = (Z.grad f + f) exp(s) for every f; applied three times (poly is quadratic),
    % int_T poly exp(s) = sum_e int_e (Z.n_e) B exp(s), B = poly - Z.grad poly + (Z.grad)^2 poly.
    % Where s varies by at most 1 on T: Gauss-Duffy rule.
    alpha = repmat(alpha,size(c_ij,1),1); beta = repmat(beta,1,size(c_ij,2));
    I = zeros(size(c_ij)); s_mean = (s{1}+s{2}+s{3})/3; 

    % Almost constant exponential: Gauss-Duffy rule
    quasi_const = max(max(abs(s{1}-s_mean),abs(s{2}-s_mean)),abs(s{3}-s_mean))<=1;
    if any(quasi_const(:))
        lam_q = prm.quad.lam;
        E = exp(s{1}(quasi_const)*lam_q(:,1).'+s{2}(quasi_const)*lam_q(:,2).'+s{3}(quasi_const)*lam_q(:,3).');
        poly = c_ij(quasi_const)*(lam_q(:,i).*lam_q(:,j)).'+c_0+alpha(quasi_const)*lam_q(:,j).'+beta(quasi_const)*lam_q(:,i).';
        I(quasi_const) = area*((poly.*E)*prm.quad.w(:));
    end
              
    % General case: sum over the edges, B quadratic along each edge
    general = ~quasi_const;
    if any(general(:))
        c_ij = c_ij(general); alpha = alpha(general); beta = beta(general);
        grad_s2 = abs(grad_s{1}(general)).^2+abs(grad_s{2}(general)).^2;
        Z_x = conj(grad_s{1}(general))./grad_s2; Z_y = conj(grad_s{2}(general))./grad_s2;
        ZgN_i = Z_x*gradN(i,1)+Z_y*gradN(i,2); ZgN_j = Z_x*gradN(j,1)+Z_y*gradN(j,2);
        B = @(lam)c_ij*lam(i)*lam(j)+c_0+alpha*lam(j)+beta*lam(i)...
                   -(c_ij.*(lam(i)*ZgN_j+lam(j)*ZgN_i)+alpha.*ZgN_j+beta.*ZgN_i)+2*c_ij.*ZgN_i.*ZgN_j;
        bary_vtx = eye(3); edge_sum = 0;
        for v = 1:3
            v_next = mod(v,3)+1; edge_vec = vtx_T(v_next,:)-vtx_T(v,:);
            B0 = B(bary_vtx(v,:)); Bm = B((bary_vtx(v,:)+bary_vtx(v_next,:))/2); B1 = B(bary_vtx(v_next,:));
            [H0,H1,H2] = edge_moments(s{v}(general),s{v_next}(general),prm.XW);
            edge_sum = edge_sum+(Z_x*edge_vec(2)-Z_y*edge_vec(1)).*(B0.*H0+(4*Bm-3*B0-B1).*H1+2*(B0-2*Bm+B1).*H2);
        end
        I(general) = edge_sum;
    end
end

function [H0,H1,H2] = edge_moments(s0,s1,XW)
    % H_n = int_0^1 t^n exp(s0 + (s1-s0) t) dt: recurrence
    z = s1-s0; exp_s1 = exp(s1);
    H0 = (exp_s1-exp(s0))./z; H1 = (exp_s1-H0)./z; H2 = (exp_s1-2*H1)./z;

    % Gauss rule for |z| <= 1
    quasi_const = abs(z)<=1;
    if any(quasi_const(:))
        t = XW(:,1); w = XW(:,2);
        E = exp(s0(quasi_const)+z(quasi_const)*t.');
        H0(quasi_const) = E*w; H1(quasi_const) = E*(w.*t); H2(quasi_const) = E*(w.*t.^2);
    end
end
          
%% EVALUATION AND ERROR QUADRATURE
function [uh,grad_uh] = eval_uh(sol_h,mesh,e,lam,k)
    % u_h and grad u_h in triangle e at the points with barycentric coordinates lam
    vtx_id = mesh.elt(e,:); vtx_T = mesh.vtx(vtx_id,:);
    hat_coef = inv([ones(3,1),vtx_T]); gradN = hat_coef(2:3,:).';
    Xq = lam*vtx_T; uh = 0; grad_uh = 0;
    for i = 1:3
        n = vtx_id(i); coef_n = sol_h.coef(n,:).'; d = sol_h.d{n};
        Phi = exp(wave_exp(sol_h,n,Xq,mesh.vtx,k));
        U_n = Phi*coef_n;
        uh = uh+lam(:,i).*U_n;
        if nargout>1 
            grad_uh = grad_uh+U_n*gradN(i,:)+lam(:,i).*[Phi*(1i*k*d(:,1).*coef_n),Phi*(1i*k*d(:,2).*coef_n)];
        end
    end 
end

function [err_quad,norm2_u] = error_quadrature(mesh,W_tr,prm)
    % Per triangle: quadrature nodes and weights and exact u, grad u; norm2_u = |u|^2_{H1_k}.
    % err_quad(e).lam: barycentric coordinates of the nodes, .w: weights, .u, .grad_u: exact
    % solution and gradient at the nodes
    k = prm.k; quad = prm.quad; Ne = size(mesh.elt,1);
    zeta = zeros(size(mesh.vtx,1),1);
    for n = 1:numel(zeta), zeta(n) = max(vecnorm(real(W_tr.d{n}),2,2)); end
    err_quad = struct('lam',cell(Ne,1),'w',[],'u',[],'grad_u',[]); norm2_u = 0;
    for e = 1:Ne 
        vtx_T = mesh.vtx(mesh.elt(e,:),:);
        lev = max(0,ceil(log2(max(pdist(vtx_T))*(k*max(zeta(mesh.elt(e,:)))+prm.k_u)/prm.phase_max)));
        sub_tri = eye(3);
        for l = 1:lev, sub_tri = refine_triangles(sub_tri); end
        n_sub = size(sub_tri,3); 
        lam = zeros(numel(quad.w)*n_sub,3);
        for c = 1:3, lam(:,c) = reshape(quad.lam*reshape(sub_tri(:,c,:),3,n_sub),[],1); end
        err_quad(e).lam = lam; 
        area = abs(det([vtx_T(2,:)-vtx_T(1,:);vtx_T(3,:)-vtx_T(1,:)]))/2;
        err_quad(e).w = repmat(area/4^lev*quad.w(:),n_sub,1);
        [err_quad(e).u,err_quad(e).grad_u] = prm.ex(lam*vtx_T);
        norm2_u = norm2_u+err_quad(e).w.'*(abs(err_quad(e).u).^2+k^-2*sum(abs(err_quad(e).grad_u).^2,2));
    end
end

%% FIGURE
function figs = plot_fields(TR,mesh,sol_h_last,prm)  
    res = 6e+2; R = max(abs(mesh.vtx(:))); 
    [Xg,Yg] = meshgrid(linspace(-R,R,res)); pts = [Xg(:),Yg(:)];
    tri_id = pointLocation(TR,pts);
    u = nan(size(pts,1),1); u(~isnan(tri_id)) = prm.ex(pts(~isnan(tri_id),:));
    err_pt = {nan(size(u)),nan(size(u))};
    for e = unique(tri_id(~isnan(tri_id))).' 
        sel = tri_id==e;
        lam = cartesianToBarycentric(TR,tri_id(sel),pts(sel,:));
        for fam = 1:2, err_pt{fam}(sel) = abs(u(sel)-eval_uh(sol_h_last{fam},mesh,e,lam,prm.k)); end
    end
    vals = [err_pt{1};err_pt{2}]; vals = vals(vals>0 & isfinite(vals));
    plot_vals = {real(u),err_pt{1},err_pt{2}};
    figs = gobjects(1,3);
    for i_fig = 1:3
        figs(i_fig) = figure('Color','w');
        ax = axes;
        pcolor(ax,Xg,Yg,reshape(plot_vals{i_fig},res,res)); shading(ax,'flat'); axis(ax,'equal','tight','off');
        cb = colorbar(ax);
        if i_fig>1   
            elim = [min(vals),max(vals)];
            colormap(ax,'hot'); set(ax,'ColorScale','log'); clim(ax,elim); log_colorbar_ticks(cb,elim);
        end
    end
end
    