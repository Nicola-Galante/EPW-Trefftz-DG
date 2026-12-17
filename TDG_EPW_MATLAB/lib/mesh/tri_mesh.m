function mesh = tri_mesh(N)
    % Subdivision of (0,1)^3: N^3 cubes, 6 tetrahedra each (one per type). mesh.el(e): V
    % (vertices), c (center), faces(f).V, .n (unit normal); mesh.type(e), mesh.ntypes;
    % mesh.nb(e,f): neighbor across face f (0 on the boundary); mesh.ref(t):
    % first element of type t; mesh.diam: diameter of the tetrahedra.
    % In the small cube with lowest vertex cube_origin(ic,:), tetrahedron t has the vertices
    % of the path from cube_origin(ic,:) to cube_origin(ic,:)+(1,1,1) along the axes axis_order(t,:)
    axis_order = perms(1:3); n_types = size(axis_order,1); unit = eye(3);
    [i,j,l] = ndgrid(0:N-1); cube_origin = [i(:),j(:),l(:)];
    n_cubes = size(cube_origin,1); Ne = n_types*n_cubes; 
    vtx_int = zeros(4,3,Ne); type = zeros(Ne,1); 
    for ic = 1:n_cubes
        for t = 1:n_types 
            e = (ic-1)*n_types+t; p = axis_order(t,:); type(e) = t;
            vtx_int(:,:,e) = cube_origin(ic,:)+[0,0,0;unit(p(1),:);unit(p(1),:)+unit(p(2),:);1,1,1];
        end
    end
             
    % Neighbors: faces with the same 3 global vertices
    vtx_id = reshape(vtx_int(:,1,:)+(N+1)*vtx_int(:,2,:)+(N+1)^2*vtx_int(:,3,:),4,Ne).';
    face_loc = {[2,3,4],[1,3,4],[1,2,4],[1,2,3]};
    face_ids = zeros(4*Ne,3);
    for f = 1:4, face_ids((f-1)*Ne+(1:Ne),:) = sort(vtx_id(:,face_loc{f}),2); end
    [~,~,face_label] = unique(face_ids,'rows');
    [sorted_label,row] = sort(face_label);
    neighbor = zeros(Ne,4);   
    for q = find(sorted_label(1:end-1)==sorted_label(2:end)).'
        row1 = row(q); row2 = row(q+1);  
        e1 = mod(row1-1,Ne)+1; f1 = ceil(row1/Ne);
        e2 = mod(row2-1,Ne)+1; f2 = ceil(row2/Ne);
        neighbor(e1,f1) = e2; neighbor(e2,f2) = e1;
    end
       
    % Vertices, centers and faces with outward unit normals
    el = repmat(struct('V',[],'c',[],'faces',[]),Ne,1);
    for e = 1:Ne
        vtx = vtx_int(:,:,e)/N; center = mean(vtx,1);
        faces = repmat(struct('V',[],'n',[]),4,1);
        for f = 1:4
            face_vtx = vtx(face_loc{f},:);
            normal = cross(face_vtx(2,:)-face_vtx(1,:),face_vtx(3,:)-face_vtx(1,:));
            normal = normal/norm(normal);
            if (face_vtx(1,:)-center)*normal.'<0, normal = -normal; face_vtx = face_vtx([1,3,2],:); end
            faces(f).V = face_vtx; faces(f).n = normal;
        end
        el(e).V = vtx; el(e).c = center; el(e).faces = faces;
    end
       
    % First element of each type, diameter of the tetrahedra
    first_of_type = arrayfun(@(t)find(type==t,1),1:n_types);
    mesh = struct('el',{el},'type',type,'nb',neighbor,'ntypes',n_types,'ref',first_of_type,'diam',sqrt(3)/N);
end
