function mesh = build_mesh(TR)
    % PUM mesh from the triangulation TR. mesh.vtx: vertices; mesh.elt: triangles (vertex
    % indices); mesh.patch{n}: vertices of the support of the hat function N_n;
    % mesh.diam(n): diameter of that support; mesh.bnd: boundary edges (vertex indices);
    % mesh.bnormal: their outward unit normals.     
    vtx = TR.Points; elt = TR.ConnectivityList; Nv = size(vtx,1);
    attached = vertexAttachments(TR);
    patch_vtx = cell(Nv,1); diam = zeros(Nv,1);
    for n = 1:Nv
        patch_vtx{n} = unique(elt(attached{n},:));
        diam(n) = max(pdist(vtx(patch_vtx{n},:)));
    end    
    bnd = freeBoundary(TR);
    bnormal = zeros(size(bnd,1),2);
    for e = 1:size(bnd,1)
        tri_of_edge = edgeAttachments(TR,bnd(e,1),bnd(e,2));
        v_opp = setdiff(elt(tri_of_edge{1},:),bnd(e,:)); 
        edge_vec = vtx(bnd(e,2),:)-vtx(bnd(e,1),:);
        bnormal(e,:) = [edge_vec(2),-edge_vec(1)]/norm(edge_vec);
        if (vtx(v_opp,:)-vtx(bnd(e,1),:))*bnormal(e,:).'>0, bnormal(e,:) = -bnormal(e,:); end
    end 
    mesh = struct('vtx',vtx,'elt',elt,'patch',{patch_vtx},'diam',diam,'bnd',bnd,'bnormal',bnormal);
end
