function el_id = locate_points(pts,mesh)
    % Convex element containing each point (0 means outside the mesh).
    % mesh.el(e).faces(f).V (vertices), .n (outward normal).
    el_id = zeros(size(pts,1),1); 
    for e = 1:numel(mesh.el)
        free = find(el_id==0); % points not located yet
        inside = true(numel(free),1);  
        for F = mesh.el(e).faces.'
            inside = inside & (pts(free,:)-F.V(1,:))*F.n.'<=1e-12;
        end
        el_id(free(inside)) = e;
    end
end
