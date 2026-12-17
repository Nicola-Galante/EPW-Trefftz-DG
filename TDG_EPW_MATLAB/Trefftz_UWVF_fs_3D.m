% UWVF with propagative (PPW) or evanescent (EPW) plane waves for the fundamental
% solution in the cube (0,1)^3 (source at distance lambda/2 from the face x = 0):
% relative H1_kappa error versus the number P of waves per element. D_K, its SVD
% and the coupling blocks are computed once per element type. Requires the folder lib.
clear; clc; addpath(genpath(fullfile(fileparts(mfilename('fullpath')),'lib')));

% Parameters
k = 16;                   % wavenumber kappa       
x_s = [-pi/k,0.5,0.5];    % source: distance lambda/2 from the face x = 0
P_vec = 2.^(0:11);        % trial waves per element
oversampling = 1.1;       % P_test = ceil(oversampling*P_trial) test waves
N_div = 2;                % cubes per side (6*N_div^3 tetrahedra)     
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
mesh = tri_mesh(N_div);
prm = struct('k',k,'exact',@(x)fundamental_3d(x,k,x_s),'epsil',epsil,...
             'XW',XW,'quad',quad,'lev_min',lev_min,'phase_max',phase_max,...
             'tol_gmres',tol_gmres,'maxit',maxit,'oversampling',oversampling);    
Ne = numel(mesh.el);  
  
% Solutions and errors  
names = {'PPW','EPW'}; nP = numel(P_vec); err = nan(2,nP); sol_h_last = cell(1,2);
for fam = 1:2
    for iP = 1:nP
        P_trial = P_vec(iP);     
        fprintf('\n%s, P = %d\n',names{fam},P_trial);
        d_te = epw_directions_3d(ceil(oversampling*P_trial),k,mesh.el(1).V-mesh.el(1).c,true,mesh.diam);
        if fam==2 && all(imag(d_te)==0,'all')
            err(2,iP) = err(1,iP); % EPW sets = PPW sets      
            if iP==nP, sol_h_last{2} = sol_h_last{1}; end
            fprintf('No EPWs in the test set: same as PPW\n');
            continue
        end
        sol_h = solve_uwvf(P_trial,fam==2,mesh,prm);
        t0 = tic;
        e2 = h1_error(sol_h,mesh,prm);    
        err(fam,iP) = sqrt(e2(1)/e2(2));
        fprintf('relative H1_kappa error = %.2e, %.1f s\n',err(fam,iP),toc(t0));
        if iP==nP, sol_h_last{fam} = sol_h; end      
    end
end

% Plots  
DOFs = Ne*P_vec;
figure;  
loglog(DOFs,err(1,:),'-o',DOFs,err(2,:),'-s','LineWidth',2,'MarkerSize',8); grid on;
xlabel('Number of DOFs','Interpreter','latex','FontSize',14);  
ylabel('Relative $H^1_\kappa$-error','Interpreter','latex','FontSize',14);
legend(names,'Interpreter','latex','FontSize',12,'Location','southwest');
set(gca,'TickLabelInterpreter','latex','FontSize',13);   

fprintf('\nPlot generation\n');
plot_planes(mesh,sol_h_last,prm);
plot_surface(mesh,sol_h_last,prm);     
  
%% UWVF SOLUTION
function sol_h = solve_uwvf(P_trial,epw,mesh,prm)
    % sol_h.d: trial directions, sol_h.a{t}: their normalizations on the
    % elements of type t, sol_h.u{e}: coefficients u_K of element e
    k = prm.k; el = mesh.el; Ne = numel(el); n_types = mesh.ntypes; quad = prm.quad;
    P_test = ceil(prm.oversampling*P_trial);
    a_tr = cell(n_types,1); a_te = cell(n_types,1);
    for t = 1:n_types     
        e = mesh.ref(t);
        [d_tr,a_tr{t}] = epw_directions_3d(P_trial,k,el(e).V-el(e).c,epw,mesh.diam);
        [d_te,a_te{t}] = epw_directions_3d(P_test,k,el(e).V-el(e).c,epw,mesh.diam);
    end

    % Local matrices D_K and truncated SVD (once per type), reduced rhs   
    t0 = tic;
    U = cell(n_types,1); V = cell(n_types,1); Sinv = cell(n_types,1); R_K = zeros(n_types,1);
    for t = 1:n_types 
        e = mesh.ref(t);
        D = uwvf_local_matrix(el(e),d_te,d_tr,a_te{t},a_tr{t},k,quad);
        [U{t},S,V{t},R_K(t)] = truncated_svd(D,prm.epsil);
        Sinv{t} = 1./S;
    end
    off = [0;cumsum(R_K(mesh.type))]; R = off(end);    
    lev = wave_quad_level(d_te,mesh.diam,k,prm.phase_max,prm.lev_min);
    b = zeros(R,1);
    for e = 1:Ne 
        t = mesh.type(e);
        b_K = zeros(P_test,1);
        for f = find(mesh.nb(e,:)==0)
            b_K = add_robin_rhs(b_K,el(e).faces(f),d_te,a_te{t},el(e).c,k,prm.exact,quad,lev);
        end
        b(off(e)+1:off(e+1)) = Sinv{t}.*(U{t}'*b_K);
    end
    fprintf('Matrices D_K, SVD and rhs: reduced system %d (instead of %d), %.1f s\n',...
        R,Ne*P_trial,toc(t0));  

    % Blocks B_KK' = Sigma_K^-1 U_K^* C_KK' V_K' of the reduced system (once per type and face) 
    t0 = tic;
    B_type = cell(n_types,4);     
    for e = 1:Ne
        t = mesh.type(e);
        for f = find(mesh.nb(e,:)>0) 
            if ~isempty(B_type{t,f}), continue; end
            e_nb = mesh.nb(e,f); t_nb = mesh.type(e_nb);
            C = uwvf_coupling_block(el(e).faces(f),d_te,d_tr,el(e).c,el(e_nb).c,a_te{t},a_tr{t_nb},k,quad);
            B_type{t,f} = Sinv{t}.*(U{t}'*(C*V{t_nb}));
        end
    end    
    Blk = cell(Ne,1); nbr = cell(Ne,1);
    for e = 1:Ne 
        f = find(mesh.nb(e,:)>0);
        Blk{e} = B_type(mesh.type(e),f);
        nbr{e} = mesh.nb(e,f);    
    end
    fprintf('Matrices C_KK'' and assembling reduced system, %.1f s\n',toc(t0));

    % GMRES on (I - B) v = b, then coefficients u_K = V_K v_K
    t0 = tic;
    [v,flag,~,iter] = gmres(@(x)apply_I_minus_B(x,Blk,nbr,off),b,[],prm.tol_gmres,min(R,prm.maxit));
    u = cell(Ne,1);
    for e = 1:Ne
        u{e} = V{mesh.type(e)}*v(off(e)+1:off(e+1));     
    end
    fprintf('GMRES (%d iterations), %.1f s\n',iter(end),toc(t0));
    if flag~=0, warning('GMRES did not converge (flag %d).',flag); end
    sol_h = struct('d',d_tr,'a',{a_tr},'u',{u});
end

%% ERRORS
function e2 = h1_error(sol_h,mesh,prm)
    % e2 = [sum_K |u - u_h|^2_{H1_k(K)}, sum_K |u|^2_{H1_k(K)}], with a
    % composite Gauss-Duffy rule on 8^lev sub-tetrahedra of every element.
    % The elements of one type are treated togheter. 
    k = prm.k; d_tr = sol_h.d; P_trial = size(d_tr,1);
    lev = wave_quad_level(d_tr,mesh.diam,k,prm.phase_max,prm.lev_min);
    [lam_q,w_q] = gauss_duffy_tetrahedron(size(prm.XW,1));
    nq = numel(w_q); e2 = [0,0];                     
    for t = 1:mesh.ntypes     
        els_t = find(mesh.type==t).';
        c_els = cat(1,mesh.el(els_t).c);
        u_K = [sol_h.u{els_t}];
        a_tr = sol_h.a{t}.';
    
        % Nodes y_q = x - c_K (the same for all elements of type t) and weights w of the composite rule   
        vtx_ref = mesh.el(els_t(1)).V-c_els(1,:); sub_tet = reshape(vtx_ref,4,3,1);
        for l = 1:lev, sub_tet = refine_tetrahedra(sub_tet); end
        n_sub = size(sub_tet,3); y_q = zeros(nq*n_sub,3);
        for it = 1:n_sub
            y_q((it-1)*nq+(1:nq),:) = lam_q*sub_tet(:,:,it);
        end
        vol = abs(det(vtx_ref(2:4,:)-vtx_ref(1,:)))/6; w = repmat(vol/8^lev*w_q(:),n_sub,1);
    
        % Blocks of nodes: u_h and grad u_h on all the elements of type t  
        bs = max(1,floor(5e+5/P_trial));
        for first = 1:bs:numel(w) 
            idx = first:min(first+bs-1,numel(w));
            y_blk = y_q(idx,:); w_blk = w(idx);
            Phi = exp(1i*k*(y_blk*d_tr.')-a_tr);
            uh = Phi*u_K; 
            uh_x = Phi*((1i*k*d_tr(:,1)).*u_K);    
            uh_y = Phi*((1i*k*d_tr(:,2)).*u_K);
            uh_z = Phi*((1i*k*d_tr(:,3)).*u_K);
            for ie = 1:numel(els_t) 
                [u,grad_u] = prm.exact(c_els(ie,:)+y_blk);
                err_grad = abs(grad_u(:,1)-uh_x(:,ie)).^2+...
                    abs(grad_u(:,2)-uh_y(:,ie)).^2+abs(grad_u(:,3)-uh_z(:,ie)).^2;
                e2 = e2+[w_blk.'*(abs(u-uh(:,ie)).^2+k^-2*err_grad),...
                    w_blk.'*(abs(u).^2+k^-2*sum(abs(grad_u).^2,2))];
            end 
        end
    end
end

%% FIGURE
function figs = plot_planes(mesh,sol_h_last,prm)
    % On the planes {x = 1/2}, {y = 1/2}, {z = 1/2}, with the boundary mesh drawn transparent
    res = 6e+2; 
    s_grid = linspace(0,1,res); [G1,G2] = meshgrid(s_grid,s_grid); half = .5*ones(res);
    planes = {{half,G1,G2},{G1,half,G2},{G1,G2,half}};
    re_u = cell(1,3); err_pt = cell(2,3);
    for ip = 1:3    
        [Xg,Yg,Zg] = planes{ip}{:};
        pts = [Xg(:),Yg(:),Zg(:)];
        el_id = locate_points(pts,mesh);
        u = prm.exact(pts);
        re_u{ip} = reshape(real(u),res,res);
        for fam = 1:2
            err_pt{fam,ip} = reshape(abs(u-eval_uh(pts,el_id,mesh,sol_h_last{fam},prm.k)),res,res);
        end
    end  
    vals = [err_pt{:}]; vals = vals(vals>0);
    elim = [min(vals),max(vals)];
    plot_vals = [re_u;err_pt]; 
    bnd_vtx = boundary_faces(mesh);
    figs = gobjects(1,3);
    for i_fig = 1:3
        figs(i_fig) = figure;
        ax = axes; hold(ax,'on'); view(ax,3);    
        for ip = 1:3
            [Xg,Yg,Zg] = planes{ip}{:};
            surf(ax,Xg,Yg,Zg,plot_vals{i_fig,ip},'EdgeColor','none','FaceColor','interp');
        end
        patch(ax,'Vertices',bnd_vtx,'Faces',reshape(1:size(bnd_vtx,1),3,[]).',...
            'FaceColor',[0.8,0.8,0.8],'FaceAlpha',0.08,'EdgeColor',[0.6,0.6,0.6]);
        axis(ax,'equal','off'); cb = colorbar(ax);
        if i_fig>1, colormap(ax,'hot'); set(ax,'ColorScale','log'); clim(ax,elim); log_colorbar_ticks(cb,elim); end
    end 
end

function figs = plot_surface(mesh,sol_h_last,prm)
    res = 60;
    [lam1,lam2] = meshgrid(linspace(0,1,res)); keep = lam1+lam2<=1;
    lam1 = lam1(keep); lam2 = lam2(keep); lam3 = 1-lam1-lam2; tri = delaunay(lam1,lam2);
    surf_vtx = []; surf_tri = []; re_u = []; err_pt = cell(1,2);
    for e = 1:numel(mesh.el)
        for f = find(mesh.nb(e,:)==0)  
            face_vtx = mesh.el(e).faces(f).V;     
            pts = lam1*face_vtx(1,:)+lam2*face_vtx(2,:)+lam3*face_vtx(3,:);
            u = prm.exact(pts);
            surf_tri = [surf_tri;tri+size(surf_vtx,1)]; surf_vtx = [surf_vtx;pts]; re_u = [re_u;real(u)];
            for fam = 1:2
                err_pt{fam} = [err_pt{fam};abs(u-eval_uh(pts,e*ones(size(pts,1),1),mesh,sol_h_last{fam},prm.k))];
            end
        end
    end
    vals = [err_pt{1};err_pt{2}]; vals = vals(vals>0);
    elim = [min(vals),max(vals)];
    plot_vals = {re_u,err_pt{1},err_pt{2}}; 
    figs = gobjects(1,3);
    for i_fig = 1:3
        figs(i_fig) = figure;         
        ax = axes; view(ax,3);
        patch(ax,'Vertices',surf_vtx,'Faces',surf_tri,'FaceVertexCData',plot_vals{i_fig},...
            'FaceColor','interp','EdgeColor','none');
        axis(ax,'equal','off'); cb = colorbar(ax);
        if i_fig>1, colormap(ax,'hot'); set(ax,'ColorScale','log'); clim(ax,elim); log_colorbar_ticks(cb,elim); end
    end
end
      
function bnd_vtx = boundary_faces(mesh)
    bnd_vtx = [];
    for e = 1:numel(mesh.el)
        for f = find(mesh.nb(e,:)==0)      
            bnd_vtx = [bnd_vtx;mesh.el(e).faces(f).V];
        end
    end
end

function uh = eval_uh(pts,el_id,mesh,sol_h,k)  
    uh = nan(size(pts,1),1);
    for e = unique(el_id(el_id>0)).'
        in_e = el_id==e;  
        uh(in_e) = exp(1i*k*((pts(in_e,:)-mesh.el(e).c)*sol_h.d.')-sol_h.a{mesh.type(e)}.')*sol_h.u{e};
    end
end
     