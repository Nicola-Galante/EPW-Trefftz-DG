function [Xq,w] = polygon_rule(poly_vtx,quad,lev)
    % Composite rule on a convex polygon in 3D. The polygon with vertices poly_vtx is
    % split into the fan triangles (x_1, x_t, x_t+1), each of them into 4^lev equal
    % sub-triangles, with the triangle rule quad (gauss_duffy_triangle) on each one.
    % Xq: nodes, w: weights. For a triangle, the fan is the triangle itself.
    Xq = []; w = [];  
    for it = 2:size(poly_vtx,1)-1
        sub_tri = poly_vtx([1,it,it+1],:);
        for l = 1:lev, sub_tri = refine_triangles(sub_tri); end
        n_sub = size(sub_tri,3);
        Xq_t = zeros(numel(quad.w)*n_sub,3);
        for dim = 1:3
            Xq_t(:,dim) = reshape(quad.lam*reshape(sub_tri(:,dim,:),3,n_sub),[],1);
        end
        area_sub = norm(cross(poly_vtx(it,:)-poly_vtx(1,:),poly_vtx(it+1,:)-poly_vtx(1,:)))/2/4^lev;
        Xq = [Xq;Xq_t]; w = [w;repmat(area_sub*quad.w(:),n_sub,1)];
    end
end
