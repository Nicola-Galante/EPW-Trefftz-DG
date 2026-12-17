% H1 projection of three Helmholtz solutions (circular wave J_5, corner singularity
% J_{5/2}, fundamental solution) onto P propagative (PPW) or evanescent (EPW) plane
% waves on a triangle: relative H1_kappa error versus P, and plots of the solutions
% and of the pointwise errors for the largest P. Requires the folder lib.
clear; clc; addpath(genpath(fullfile(fileparts(mfilename('fullpath')),'lib')));

% Parameters
k = 8;                              % wavenumber
epsil = 1e-14;                      % relative SVD truncation threshold
oversampling = 1.1;                 % P_test = ceil(oversampling*P_trial) test waves
P_vec = 2.^(0:10);                  % numbers of trial waves
quad_opts.n_gauss = 10;             % quadrature: 4^lev sub-triangles, n_gauss^2 nodes each,
quad_opts.lev_min = 2;              % lev = smallest level >= lev_min such that there are
quad_opts.nodes_per_wavelength = 4; % at least nodes_per_wavelength Gauss nodes per shortest
                                    % wavelength of the rhs integrands along every edge

vtx = [0,0;2,0;.5,1];               % triangle K  
x_c = mean(vtx,1);                  % center of the waves

% Exact solutions (J_5 and J_{5/2} centered at the first vertex, source of the
% fundamental solution at distance lambda/2 from one edge)
tangent = (vtx(3,:)-vtx(2,:))/norm(vtx(3,:)-vtx(2,:));
x_s = (vtx(2,:)+vtx(3,:))/2-(pi/k)*[-tangent(2),tangent(1)];
cases = struct(...
    'label',{'$J_5$ (circular wave)','$J_{5/2}$ (corner singularity)','Fundamental solution'},...
    'type',{'bessel','bessel','fundamental'},...
    'nu',{5,2.5,NaN},...
    'x_0',{[0,0],[0,0],[NaN,NaN]},...
    'x_s',{[NaN,NaN],[NaN,NaN],x_s});
nc = numel(cases); nP = numel(P_vec);

P_prop = 2*k*max(pdist(vtx)); % P <= P_prop: all the "EPWs" are propagative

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
    [d_tr,a_tr] = epw_directions_2d(P_trial,k,vtx-x_c,is_epw,diam);
    [d_te,a_te] = epw_directions_2d(P_test,k,vtx-x_c,is_epw,diam);

    A = gram_matrix(vtx-x_c,d_tr,a_tr,d_te,a_te,k,quad_opts.n_gauss).*(1+conj(d_te)*d_tr.');

    zeta_max = max(1,2*(P_test/4)/(k*diam));
    phase = 2*pi*quad_opts.n_gauss/quad_opts.nodes_per_wavelength;
    lev = max(quad_opts.lev_min,ceil(log2(diam*k*(zeta_max+1)/phase)));
    b = quad_triangle(@(Xq)rhs_integrand(Xq,cases,k,x_c,d_te,a_te),vtx,quad_opts.n_gauss,lev);
    b = reshape(b,P_test,numel(cases));

    [U,S,V] = truncated_svd(A,epsil);  
    coef = V*((U'*b)./S);

    e2 = quad_triangle(@(Xq)error_integrand(Xq,cases,k,x_c,coef,d_tr,a_tr),vtx,quad_opts.n_gauss,lev);
    nc = numel(cases); err = sqrt(real(e2(1:nc))./real(e2(nc+1:end))).';

    proj = struct('coef',coef,'d',d_tr,'a',a_tr);
end

function integrand = rhs_integrand(Xq,cases,k,x_c,d_te,a_te)
    % u conj(phi_q) + k^-2 grad u.conj(grad phi_q) = (u - (1i/k) grad u.conj(d_q)) conj(phi_q)
    % for every case and test wave q (P_test columns per case)
    conj_phi = exp(-1i*k*((Xq-x_c)*d_te')-a_te.');
    [u,ux,uy] = exact_solutions(Xq,cases,k);
    P_test = size(d_te,1);
    integrand = zeros(size(Xq,1),numel(cases)*P_test);
    for j = 1:numel(cases)
        integrand(:,(j-1)*P_test+(1:P_test)) = conj_phi.*...
            (u(:,j)-(1i/k)*(ux(:,j)*d_te(:,1)'+uy(:,j)*d_te(:,2)'));
    end   
end

function integrand = error_integrand(Xq,cases,k,x_c,coef,d,a)
    % [ |u - u_h|^2 + k^-2 |grad(u - u_h)|^2 , |u|^2 + k^-2 |grad u|^2 ]
    [u,ux,uy] = exact_solutions(Xq,cases,k);
    [uh,uhx,uhy] = eval_waves(Xq,x_c,coef,d,a,k);
    integrand = [abs(u-uh).^2+k^-2*(abs(ux-uhx).^2+abs(uy-uhy).^2),...
                 abs(u).^2+k^-2*(abs(ux).^2+abs(uy).^2)];
end

function [uh,uhx,uhy] = eval_waves(Xq,x_c,coef,d,a,k)
    % u_h = sum_l coef_l exp(1i*k*d_l.(x - x_c) - a_l) and its gradient
    Phi = exp(1i*k*((Xq-x_c)*d.')-a.');
    uh = Phi*coef;
    uhx = Phi*(1i*k*d(:,1).*coef);
    uhy = Phi*(1i*k*d(:,2).*coef);
end
  
%% EXACT SOLUTIONS 
function [u,ux,uy] = exact_solutions(Xq,cases,k)
    % Values and gradients at the points Xq, one column per case
    n_pts = size(Xq,1);
    u = zeros(n_pts,numel(cases)); ux = u; uy = u;
    for j = 1:numel(cases)
        sol = cases(j);
        switch sol.type
            case 'fundamental' % (i/4) H_0^(1)(k |x - x_s|)
                x_rel = Xq-sol.x_s; r = vecnorm(x_rel,2,2);
                u(:,j) = (1i/4)*besselh(0,1,k*r);
                ur_over_r = (-1i*k/4)*besselh(1,1,k*r)./r;
                ux(:,j) = ur_over_r.*x_rel(:,1);
                uy(:,j) = ur_over_r.*x_rel(:,2);
            case 'bessel' % J_nu(k r) exp(1i nu theta), centered at x_0
                x_rel = Xq-sol.x_0; r = vecnorm(x_rel,2,2);
                e_th = exp(1i*sol.nu*atan2(x_rel(:,2),x_rel(:,1)));
                u(:,j) = bessel_J(sol.nu,k*r).*e_th;
                u_r = k/2*(bessel_J(sol.nu-1,k*r)-bessel_J(sol.nu+1,k*r)).*e_th;
                u_th = 1i*sol.nu*u(:,j);
                ux(:,j) = (x_rel(:,1).*r.*u_r-x_rel(:,2).*u_th)./r.^2; ux(r==0,j) = 0;
                uy(:,j) = (x_rel(:,2).*r.*u_r+x_rel(:,1).*u_th)./r.^2; uy(r==0,j) = 0;
        end
    end
end     

%% GRAM MATRIX
function S = gram_matrix(vtx_shift,d_tr,a_tr,d_te,a_te,k,n_gauss)
    % S = int_K phi_p conj(phi_q) in closed form. With y = x - x_c, phi_p conj(phi_q)
    % = exp(W.y - a_qp), W = 1i k (d_tr_p - conj(d_te_q)), a_qp = a_te_q + a_tr_p;
    % s{v}: values of W.y - a_qp at the vertex v. Since div(W exp(W.y)) = (W.W) exp(W.y),
    % int_K exp(W.y - a_qp) = sum_e (W.n_e)/(W.W) |e| int_0^1 exp(s_v + t(s_v' - s_v)) dt,
    % n_e the outward normal of the edge e = [v,v']. If all the |W.y| at the vertices
    % are at most 1 the integrand is almost constant: Gauss-Duffy rule on K.
    Wx = 1i*k*(d_tr(:,1).'-conj(d_te(:,1))); Wy = 1i*k*(d_tr(:,2).'-conj(d_te(:,2)));
    a_qp = a_te+a_tr.'; s = cell(3,1); quasi_const = true(size(Wx));
    for v = 1:3
        W_dot_y = Wx*vtx_shift(v,1)+Wy*vtx_shift(v,2);
        quasi_const = quasi_const & abs(W_dot_y)<=1;
        s{v} = W_dot_y-a_qp;
    end

    edge1 = vtx_shift(2,:)-vtx_shift(1,:); edge2 = vtx_shift(3,:)-vtx_shift(1,:);
    area2 = edge1(1)*edge2(2)-edge1(2)*edge2(1); S = zeros(size(Wx));

    % Almost constant integrand: quadrature
    [lam_q,w_q] = gauss_duffy_triangle(n_gauss); y_q = lam_q*vtx_shift;
    E = exp(Wx(quasi_const)*y_q(:,1).'+Wy(quasi_const)*y_q(:,2).'-a_qp(quasi_const));
    S(quasi_const) = abs(area2)/2*(E*w_q);    

    % General case: sum over the edges
    general = ~quasi_const;
    Wx_g = Wx(general); Wy_g = Wy(general); WW = Wx_g.^2+Wy_g.^2;
    edge_sum = zeros(size(WW));
    for v = 1:3
        v_next = mod(v,3)+1; 
        edge_vec = vtx_shift(v_next,:)-vtx_shift(v,:); edge_len = norm(edge_vec);
        n_e = sign(area2)*[edge_vec(2),-edge_vec(1)]/edge_len; 
        H = exp_edge_integral(s{v}(general),s{v_next}(general));
        edge_sum = edge_sum+(Wx_g*n_e(1)+Wy_g*n_e(2))./WW*edge_len.*H;
    end
    S(general) = edge_sum;
end      

%% QUADRATURE ON THE TRIANGLE
function I = quad_triangle(f,vtx,n_gauss,lev)
    % int_K f on 4^lev sub-triangles with an n_gauss^2 Gauss-Duffy rule on each
    [lam_q,w_q] = gauss_duffy_triangle(n_gauss);
    sub_tri = reshape(vtx,3,2,1);
    for l = 1:lev, sub_tri = refine_triangles(sub_tri); end
    nq = numel(w_q); n_sub = size(sub_tri,3);
    bs = max(1,floor(5e+3/nq)); % sub-triangles per block 
    I = 0;   
    for first = 1:bs:n_sub
        blk = sub_tri(:,:,first:min(first+bs-1,n_sub)); n_blk = size(blk,3);
        Xq = lam_q*reshape(blk(:,1,:),3,n_blk);
        Yq = lam_q*reshape(blk(:,2,:),3,n_blk); 
        area_sub = .5*abs((blk(2,1,:)-blk(1,1,:)).*(blk(3,2,:)-blk(1,2,:))...
                          -(blk(2,2,:)-blk(1,2,:)).*(blk(3,1,:)-blk(1,1,:)));
        w = w_q(:)*reshape(area_sub,1,n_blk); 
        I = I+f([Xq(:),Yq(:)]).'*w(:);
    end
end

%% FIGURE
function plot_solutions_and_errors(cases,proj_ppw,proj_epw,vtx,x_c,k)
    % 3x3 figure (one column per case): real part of the solution and pointwise errors
    % for PPW and EPW at the largest P
    [Xg,Yg] = meshgrid(linspace(min(vtx(:,1)),max(vtx(:,1)),500),...
        linspace(min(vtx(:,2)),max(vtx(:,2)),500));
    inK = inpolygon(Xg,Yg,vtx(:,1),vtx(:,2));
    pts = [Xg(inK),Yg(inK)];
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
            F = nan(size(Xg)); F(inK) = plot_vals{i_row}(:,i_case);
            ax = nexttile;
            pcolor(Xg,Yg,F); shading interp; axis equal tight off; colorbar;
            if i_row==1
                title(cases(i_case).label,'Interpreter','latex');
            else
                vals = F(F>0);
                colormap(ax,'hot'); set(ax,'ColorScale','log');
                clim([min(vals),max(vals)]);
                title(err_titles{i_row-1},'Interpreter','latex');
            end
        end
    end
end
