function y = apply_I_minus_B(x,Blk,nbr,off)
    % Product by the reduced UWVF matrix I - B (for gmres):
    % y_K = x_K - sum_j Blk{K}{j} x_{nbr{K}(j)}, x_K = x(off(K)+1:off(K+1));
    % Blk{K}{j}: block acting on the unknowns of element 
    % nbr{K}(j) (a neighbor, or K itself for a Dirichlet face).
    y = x; 
    for K = 1:numel(Blk)
        rows = off(K)+1:off(K+1);
        for j = 1:numel(Blk{K}) 
            K_nb = nbr{K}(j);
            y(rows) = y(rows)-Blk{K}{j}*x(off(K_nb)+1:off(K_nb+1));
        end
    end
end
