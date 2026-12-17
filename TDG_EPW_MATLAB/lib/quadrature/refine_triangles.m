function children = refine_triangles(tris)
    % Split every triangle into 4 at the edge midpoints.
    [~,dim,n_tri] = size(tris);
    v1 = tris(1,:,:); v2 = tris(2,:,:); v3 = tris(3,:,:);
    m12 = (v1+v2)/2; m23 = (v2+v3)/2; m31 = (v3+v1)/2;
    children = cat(1,v1,m12,m31,m12,v2,m23,m31,m23,v3,m12,m23,m31);
    children = reshape(permute(reshape(children,3,4,dim,n_tri),[1,3,2,4]),3,dim,4*n_tri);
end
