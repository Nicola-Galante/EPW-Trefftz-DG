function children = refine_tetrahedra(tets)
    % Split every tetrahedron into 8 at the edge midpoints.
    n_tet = size(tets,3);
    v1 = tets(1,:,:); v2 = tets(2,:,:); v3 = tets(3,:,:); v4 = tets(4,:,:);
    m12 = (v1+v2)/2; m13 = (v1+v3)/2; m14 = (v1+v4)/2;
    m23 = (v2+v3)/2; m24 = (v2+v4)/2; m34 = (v3+v4)/2;
    children = cat(1,v1,m12,m13,m14,m12,v2,m23,m24,m13,m23,v3,m34,m14,m24,m34,v4,...
        m12,m13,m14,m24,m12,m13,m23,m24,m13,m14,m24,m34,m13,m23,m24,m34);
    children = reshape(permute(reshape(children,4,8,3,n_tet),[1,3,2,4]),4,3,8*n_tet);
end
