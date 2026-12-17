function XW = gauss01(p)
    % Gauss-Legendre rule with p nodes on [0,1]. XW = [nodes, weights]. 
    offdiag = (1:p-1)./sqrt(4*(1:p-1).^2-1);
    [Q,D] = eig(diag(offdiag,-1)+diag(offdiag,1));
    XW = [(diag(D)+1)/2,(Q(1,:).^2).'];
end
