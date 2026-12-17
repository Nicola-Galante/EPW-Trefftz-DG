% UWVF with propagative (PPW) or evanescent (EPW) plane waves for the scattering of
% u_inc = exp(1i*kappa*d_inc.x) by the sound-soft cube [-a,a]^3 (impedance condition
% on the outer boundary): relative H1_kappa error, with respect to a reference solution
% (EPWs, P = P_ref), versus the number P of waves per element. Requires the folder lib.
clear; clc; addpath(genpath(fullfile(fileparts(mfilename('fullpath')),'lib')));

% Parameters
k = 2;                    % wavenumber kappa
d_inc = [1,1,1]/sqrt(3);  % direction of the incident plane wave
a = 1;                    % scatterer [-a,a]^3
P_vec = 2.^(0:10);        % trial waves per element
P_ref = 2^11;             % reference solution: EPWs with P_ref waves
oversampling = 1.1;       % P_test = ceil(oversampling*P_trial) test waves
epsil = 1e-14;            % relative SVD truncation threshold
p_gauss = 10;             % Gauss nodes per direction
lev_min = 1;              % minimum refinement level of the composite quadratures
nodes_per_wavelength = 7; % Gauss nodes per shortest wavelength of the rhs
                          % integrands along the sides of the sub-triangles of the boundary faces
tol_gmres = 1e-10;
maxit = 2000;

XW = gauss01(p_gauss);
[quad.lam,quad.w] = gauss_duffy_triangle(p_gauss);
phase_max = 2*pi*p_gauss/nodes_per_wavelength;
mesh = build_polysphere_mesh(a);
prm = struct('k',k,'u_inc',@(x)plane_wave(x,k,d_inc),'epsil',epsil,...
             'XW',XW,'quad',quad,'lev_min',lev_min,'phase_max',phase_max,...
             'tol_gmres',tol_gmres,'maxit',maxit,'oversampling',oversampling);
Ne = numel(mesh.el);

% Solutions and errors   
fprintf('\nReference: EPW, P = %d\n',P_ref);
sol_ref = solve_uwvf(P_ref,true,mesh,prm);
                                           
names = {'PPW','EPW'}; nP = numel(P_vec); [~,e_small] = min(mesh.diam); sol_h = cell(2,nP);          
for fam = 1:2
    for iP = 1:nP 
        P_trial = P_vec(iP);  
        fprintf('\n%s, P = %d\n',names{fam},P_trial);
        el_s = mesh.el(e_small);
        d_te = epw_directions_3d(ceil(oversampling*P_trial),k,el_s.V-el_s.c,true,mesh.diam(e_small));
        if fam==2 && all(imag(d_te)==0,'all')
            fprintf('No EPWs in the test sets: same as PPW\n');
            continue
        end
        sol_h{fam,iP} = solve_uwvf(P_trial,fam==2,mesh,prm);
    end
end

fprintf('\nComputing the relative H1_kappa errors of all the solutions (one dot per element):\n'); t0 = tic; 
computed = ~cellfun(@isempty,sol_h);
[e2,n2] = h1_errors(sol_ref,sol_h(computed),mesh,prm);
err = nan(2,nP); err(computed) = sqrt(e2/n2);
err(2,~computed(2,:)) = err(1,~computed(2,:));  
fprintf('%.1f s\n',toc(t0));

% Plots  
DOFs = Ne*P_vec;
figure;
loglog(DOFs,err(1,:),'-o',DOFs,err(2,:),'-s','LineWidth',2,'MarkerSize',8); grid on;
xlabel('Number of DOFs','Interpreter','latex','FontSize',14);
ylabel('Relative $H^1_\kappa$-error','Interpreter','latex','FontSize',14);
legend(names,'Interpreter','latex','FontSize',12,'Location','southwest');
set(gca,'TickLabelInterpreter','latex','FontSize',13);

fprintf('\nPlot generation\n');  
sol_h_last = sol_h(:,end);
if isempty(sol_h_last{2}); sol_h_last{2} = sol_h_last{1}; end
plot_solution(mesh,sol_ref,sol_h_last,k,3*a,a);

function [u,grad_u] = plane_wave(x,k,d)
    u = exp(1i*k*(x*d(:)));
    if nargout>1, grad_u = (1i*k*u).*d(:).'; end
end

%% UWVF SOLUTION
function sol_h = solve_uwvf(P_trial,epw,mesh,prm)
    % sol_h.d{e}: trial directions, sol_h.a{e}: their normalizations, sol_h.u{e}:
    % coefficients u_K of element e. Dirichlet faces (Q = -1): 
    % C_KK += int_F Q/(2i k) gamma_-^K phi_m conj(gamma_+^K phi_l).
    k = prm.k; el = mesh.el; Ne = numel(el); quad = prm.quad;
    P_test = ceil(prm.oversampling*P_trial);
    d_tr = cell(Ne,1); d_te = cell(Ne,1); a_tr = cell(Ne,1); a_te = cell(Ne,1);
    for e = 1:Ne
        [d_tr{e},a_tr{e}] = epw_directions_3d(P_trial,k,el(e).V-el(e).c,epw,mesh.diam(e));
        [d_te{e},a_te{e}] = epw_directions_3d(P_test,k,el(e).V-el(e).c,epw,mesh.diam(e));
    end

    % Local matrices D_K, truncated SVD, reduced rhs
    t0 = tic;
    U = cell(Ne,1); V = cell(Ne,1); Sinv = cell(Ne,1); b_K = cell(Ne,1); R_K = zeros(Ne,1);
    for e = 1:Ne
        D = uwvf_local_matrix(el(e),d_te{e},d_tr{e},a_te{e},a_tr{e},k,quad);
        lev = wave_quad_level(d_te{e},mesh.diam(e),k,prm.phase_max,prm.lev_min);
        rhs_K = zeros(P_test,1);
        for F = el(e).faces.'
            if F.bc==1, rhs_K = add_robin_rhs(rhs_K,F,d_te{e},a_te{e},el(e).c,k,prm.u_inc,quad,lev); end
        end
        [U{e},S,V{e},R_K(e)] = truncated_svd(D,prm.epsil);
        Sinv{e} = 1./S;
        b_K{e} = Sinv{e}.*(U{e}'*rhs_K);
    end
    off = [0;cumsum(R_K)]; 
    R = off(end);
    fprintf('Matrices D_K, SVD and rhs: reduced system %d (instead of %d), %.1f s\n',...
        R,Ne*P_trial,toc(t0));

    % Blocks B_KK' = Sigma_K^-1 U_K^* C_KK' V_K' of the reduced system
    t0 = tic;
    Blk = cell(Ne,1); nbr = cell(Ne,1);  
    for e = 1:Ne
        Blk{e} = {}; nbr{e} = []; C_KK = 0;
        for F = el(e).faces.'
            if F.bc==0                          % interior face
                e_nb = F.nb;
                C = uwvf_coupling_block(F,d_te{e},d_tr{e_nb},el(e).c,el(e_nb).c,a_te{e},a_tr{e_nb},k,quad);
                Blk{e}{end+1} = Sinv{e}.*(U{e}'*(C*V{e_nb}));
                nbr{e}(end+1) = e_nb;
            elseif F.bc==2                      % Dirichlet face (Q = -1)
                G_te = 1i*k*(d_te{e}*F.n.'-1);
                G_tr = -1i*k*(d_tr{e}*F.n.'+1);
                C_KK = C_KK-(conj(G_te)*G_tr.')...
                    .*face_integral(F.V,F.n,d_te{e},d_tr{e},el(e).c,el(e).c,a_te{e},a_tr{e},k,quad)/(2i*k);
            end                                 % Robin face (Q = 0)
        end
        if ~isscalar(C_KK)
            Blk{e}{end+1} = Sinv{e}.*(U{e}'*(C_KK*V{e}));
            nbr{e}(end+1) = e;
        end
    end
    fprintf('Matrices C_KK'' and assembling reduced system, %.1f s\n',toc(t0));

    % GMRES on (I - B) v = b, then coefficients u_K = V_K v_K  
    t0 = tic;
    [v,flag,~,iter] = gmres(@(x)apply_I_minus_B(x,Blk,nbr,off),cat(1,b_K{:}),[],...
                                 prm.tol_gmres,min(R,prm.maxit));
    u = cell(Ne,1);
    for e = 1:Ne, u{e} = V{e}*v(off(e)+1:off(e+1)); end
    fprintf('GMRES (%d iterations), %.1f s\n',iter(end),toc(t0));
    if flag~=0, warning('GMRES did not converge (flag %d).',flag); end
    sol_h = struct('d',{d_tr},'a',{a_tr},'u',{u});
end

%% ERRORS
function [e2,n2] = h1_errors(sol_ref,sol_list,mesh,prm)
    % e2(i) = sum_K |u_ref - u_i|^2_{H1_k(K)}, n2 = sum_K |u_ref|^2_{H1_k(K)}.
    % Every element is split into the pyramids, every pyramid into the tetrahedra,
    % and a composite Gauss-Duffy rule on 8^lev sub-tetrahedra is used on each
    % of them; nodes from u_ref used for all the solutions (u_ref evaluated once).
    k = prm.k; [lam_q,w_q] = gauss_duffy_tetrahedron(size(prm.XW,1));
    nq = numel(w_q); n_sol = numel(sol_list); e2 = zeros(n_sol,1); n2 = 0;
    for e = 1:numel(mesh.el)
        c_K = mesh.el(e).c;
        lev = wave_quad_level(sol_ref.d{e},mesh.diam(e),k,prm.phase_max,prm.lev_min);
 
        % Nodes y_q (relative to c_K) and weights w of the composite rule on K
        y_q = []; w = [];
        for F = mesh.el(e).faces.'
            vtx_F = F.V-c_K;
            for it = 2:size(vtx_F,1)-1
                sub_tet = [0,0,0;vtx_F([1,it,it+1],:)];
                vol = abs(det(sub_tet(2:4,:)))/6;
                for l = 1:lev, sub_tet = refine_tetrahedra(sub_tet); end
                n_sub = size(sub_tet,3);
                y_t = zeros(nq*n_sub,3);
                for is = 1:n_sub
                    y_t((is-1)*nq+(1:nq),:) = lam_q*sub_tet(:,:,is);
                end
                y_q = [y_q;y_t]; w = [w;repmat(vol/8^lev*w_q(:),n_sub,1)];
            end
        end
 
        % Blocks of nodes: u_ref and grad u_ref once, then u_h and grad u_h of every solution
        bs = max(1,floor(5e+5/size(sol_ref.d{e},1)));
        for first = 1:bs:numel(w)
            idx = first:min(first+bs-1,numel(w));
            y_blk = y_q(idx,:); w_blk = w(idx);                   
            [u_ref,grad_ref] = wave_values(y_blk,sol_ref.d{e},sol_ref.a{e},sol_ref.u{e},k);
            n2 = n2+w_blk.'*(abs(u_ref).^2+k^-2*sum(abs(grad_ref).^2,2));
            for is = 1:n_sol
                sol = sol_list{is};
                [uh,grad_uh] = wave_values(y_blk,sol.d{e},sol.a{e},sol.u{e},k);
                e2(is) = e2(is)+w_blk.'*(abs(u_ref-uh).^2+k^-2*sum(abs(grad_ref-grad_uh).^2,2));
            end
        end
        fprintf('.');
    end
    fprintf('\n');  
end

function [uh,grad_uh] = wave_values(y,d,a,u_K,k)
    Phi = exp(1i*k*(y*d.')-a.');
    uh = Phi*u_K; grad_uh = Phi*((1i*k*d).*u_K);  
end

%% FIGURE
function figs = plot_solution(mesh,sol_ref,sol_h_last,k,L,a)
    % Planes {x = 0}, {y = 0}, {z = 0}  
    res = 6e+2;
    s_grid = linspace(-L,L,res); [G1,G2] = meshgrid(s_grid,s_grid); zero_plane = zeros(res);
    planes = {{zero_plane,G1,G2},{G1,zero_plane,G2},{G1,G2,zero_plane}};
    re_u_pl = cell(1,3); err_pl = cell(2,3);
    for ip = 1:3 
        [Xg,Yg,Zg] = planes{ip}{:};
        pts = [Xg(:),Yg(:),Zg(:)];
        el_id = locate_points(pts,mesh);
        u_ref = eval_uh(pts,el_id,mesh,sol_ref,k);
        re_u_pl{ip} = reshape(real(u_ref),res,res);
        for fam = 1:2
            err_pl{fam,ip} = reshape(abs(u_ref-eval_uh(pts,el_id,mesh,sol_h_last{fam},k)),res,res);
        end
    end

    n_div = 60;
    [I,J] = meshgrid(0:n_div); keep = I+J<=n_div; I = I(keep); J = J(keep);
    lam = [1-(I+J)/n_div,I/n_div,J/n_div]; tri = delaunay(I,J);
    surf_vtx = []; surf_tri = []; u_surf = []; err_surf = cell(1,2);
    for e = 1:numel(mesh.el)
        for F = mesh.el(e).faces.'
            if F.bc~=1, continue; end
            for it = 2:size(F.V,1)-1
                pts = lam*F.V([1,it,it+1],:); el_e = e*ones(size(pts,1),1);
                u_ref = eval_uh(pts,el_e,mesh,sol_ref,k);
                surf_tri = [surf_tri;tri+size(surf_vtx,1)]; surf_vtx = [surf_vtx;pts]; u_surf = [u_surf;u_ref];
                for fam = 1:2
                    err_surf{fam} = [err_surf{fam};abs(u_ref-eval_uh(pts,el_e,mesh,sol_h_last{fam},k))];
                end
            end
        end
    end

    vals = [cell2mat(cellfun(@(E)E(:),err_pl(:),'UniformOutput',false));err_surf{1};err_surf{2}];
    vals = vals(vals>0&isfinite(vals));
    elim = [min(vals),max(vals)];

    figs = gobjects(1,6);
    plot_vals_pl = [re_u_pl;err_pl];
    plot_vals_surf = {real(u_surf),err_surf{1},err_surf{2}};
    for i_fig = 1:3
        figs(i_fig) = figure;
        ax = axes; hold(ax,'on'); view(ax,3);
        for ip = 1:3
            [Xg,Yg,Zg] = planes{ip}{:};
            surf(ax,Xg,Yg,Zg,plot_vals_pl{i_fig,ip},'EdgeColor','none','FaceColor','interp');
        end
        draw_boundaries(ax,mesh,a);
        axis(ax,'equal','off'); cb = colorbar(ax);
        if i_fig>1, colormap(ax,'hot'); set(ax,'ColorScale','log'); clim(ax,elim); log_colorbar_ticks(cb,elim); end

        figs(i_fig+3) = figure;
        ax = axes; view(ax,3);
        patch(ax,'Vertices',surf_vtx,'Faces',surf_tri,'FaceVertexCData',plot_vals_surf{i_fig},...
            'FaceColor','interp','EdgeColor','none');
        axis(ax,'equal','off'); cb = colorbar(ax);
        if i_fig>1, colormap(ax,'hot'); set(ax,'ColorScale','log'); clim(ax,elim); log_colorbar_ticks(cb,elim); end
    end
end

function draw_boundaries(ax,mesh,a)
    cube_vtx = a*[-1,-1,-1;1,-1,-1;1,1,-1;-1,1,-1;-1,-1,1;1,-1,1;1,1,1;-1,1,1];
    cube_faces = [1,2,3,4;5,6,7,8;1,2,6,5;2,3,7,6;3,4,8,7;4,1,5,8];
    patch(ax,'Vertices',cube_vtx,'Faces',cube_faces,'FaceColor',[0.25,0.25,0.25],'FaceAlpha',0.8,...
        'EdgeColor',[0.15,0.15,0.15]);
    bnd_faces = cat(1,mesh.el.faces); bnd_faces = bnd_faces([bnd_faces.bc]==1);
    n_vtx = arrayfun(@(f)size(f.V,1),bnd_faces);
    face_idx = nan(numel(bnd_faces),max(n_vtx)); offset = 0;
    for f = 1:numel(bnd_faces), face_idx(f,1:n_vtx(f)) = offset+(1:n_vtx(f)); offset = offset+n_vtx(f); end
    patch(ax,'Vertices',cat(1,bnd_faces.V),'Faces',face_idx,'FaceColor',[0.8,0.8,0.8],'FaceAlpha',0.08,...
        'EdgeColor',[0.6,0.6,0.6]);
end

function uh = eval_uh(pts,el_id,mesh,sol_h,k)
    uh = nan(size(pts,1),1);
    for e = unique(el_id(el_id>0)).'
        in_e = el_id==e;
        uh(in_e) = exp(1i*k*((pts(in_e,:)-mesh.el(e).c)*sol_h.d{e}.')-sol_h.a{e}.')*sol_h.u{e};
    end
end
