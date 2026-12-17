function mesh = build_polysphere_mesh(a) 
    % 6 cubes on the faces of the scatterer, 24 prisms along its edges, 48 tetrahedra at its
    % corners (outer vertices on the sphere of radius sqrt(11)*a). mesh.el(e): V (vertices),
    % c (center), faces(f).V, .n (outward unit normal), .nb (neighbor, 0 on the boundary),
    % .bc (0 interior, 1 Robin, 2 Dirichlet); mesh.diam(e).   
    mid = sqrt(5); corner = sqrt(11/3); % |(mid,mid,1)| = |corner*(1,1,1)| = sqrt(11)
    elem_list = {}; % {vertices, local faces}
    faces_cube = {[1,4,3,2],[5,6,7,8],[1,2,6,5],[2,3,7,6],[3,4,8,7],[4,1,5,8]};
    faces_prism = {[1,2,3],[4,5,6],[1,2,5,4],[2,3,6,5],[3,1,4,6]};
    faces_tet = {[1,2,3],[1,2,4],[1,3,4],[2,3,4]};
           
    % Cubes
    unit_cube = [0,0,0;1,0,0;1,1,0;0,1,0;0,0,1;1,0,1;1,1,1;0,1,1];
    for i_ax = 1:3 
        for side = [-1,1]
            low_corner = [-1,-1,-1]; low_corner(i_ax) = min(side,3*side);
            elem_list{end+1} = {low_corner+2*unit_cube,faces_cube};
        end
    end
        
    % Prisms along the edges
    axis_pairs = [1,2;1,3;2,3]; 
    for i_pair = 1:3
        ax1 = axis_pairs(i_pair,1); ax2 = axis_pairs(i_pair,2); ax3 = setdiff(1:3,[ax1,ax2]);
        for sign1 = [-1,1]
            for sign2 = [-1,1]
                section = [1,1;3,1;mid,mid;1,3].*[sign1,sign2];
                for tri = {[1,2,3],[1,3,4]} 
                    vtx_prism = zeros(6,3);
                    vtx_prism(:,[ax1,ax2]) = [section(tri{1},:);section(tri{1},:)];
                    vtx_prism(:,ax3) = [-1;-1;-1;1;1;1];
                    elem_list{end+1} = {vtx_prism,faces_prism};
                end
            end
        end 
    end

    % Tetrahedra at the corners
    for sx = [-1,1]
        for sy = [-1,1]
            for sz = [-1,1] 
                signs = [sx,sy,sz];
                inner = [1,1,1].*signs; outer = corner*[1,1,1].*signs;
                ring = [3,1,1;mid,mid,1;1,3,1;1,mid,mid;1,1,3;mid,1,mid].*signs;
                for ir = 1:6  
                    elem_list{end+1} = {[inner;ring(ir,:);ring(mod(ir,6)+1,:);outer],faces_tet};
                end
            end
        end
    end

    % Global vertex ids and face matching
    n_vtx = cellfun(@(L)size(L{1},1),elem_list);
    all_vtx = cell2mat(cellfun(@(L)L{1},elem_list,'UniformOutput',false).');
    [~,first_occ,id_all] = unique(round(all_vtx*1e+10),'rows','stable');
    vtx = a*all_vtx(first_occ,:); 
    vtx_id = mat2cell(id_all,n_vtx,1);
    Ne = numel(elem_list);
    face_map = containers.Map('KeyType','char','ValueType','any');
    for e = 1:Ne 
        for f = 1:numel(elem_list{e}{2})
            key = sprintf('%d_',sort(vtx_id{e}(elem_list{e}{2}{f})));
            if isKey(face_map,key)
                face_map(key) = [face_map(key);e];
            else 
                face_map(key) = e;
            end
        end
    end

    % Elements   
    el = repmat(struct('V',[],'c',[],'faces',[]),Ne,1);
    diam = zeros(Ne,1);
    for e = 1:Ne
        vtx_e = vtx(unique(vtx_id{e}),:); center = mean(vtx_e,1);
        n_faces = numel(elem_list{e}{2});
        faces = repmat(struct('V',[],'n',[],'nb',0,'bc',0),n_faces,1);
        for f = 1:n_faces
            face_ids = vtx_id{e}(elem_list{e}{2}{f});
            face_vtx = vtx(face_ids,:);
            normal = cross(face_vtx(2,:)-face_vtx(1,:),face_vtx(3,:)-face_vtx(1,:)); normal = normal/norm(normal);
            if (face_vtx(1,:)-center)*normal.'<0, normal = -normal; face_vtx = flipud(face_vtx); end
            owners = face_map(sprintf('%d_',sort(face_ids)));
            if numel(owners)==2
                faces(f).nb = owners(owners~=e); % interior: the other element
            elseif all(max(abs(face_vtx),[],2)<=a)
                faces(f).bc = 2;                 % on the scatterer  
            else
                faces(f).bc = 1;                 % outer boundary 
            end
            faces(f).V = face_vtx; faces(f).n = normal;
        end   
        el(e).V = vtx_e; el(e).c = center; el(e).faces = faces;
        diam(e) = max(pdist(vtx_e));
    end
    mesh = struct('el',{el},'diam',diam);
end
 