function L = lehmer(n)
    % Cria uma matriz de Lehmer de dimensão n x n.    
    L = zeros(n, n);
    for i = 1:n
        for j = 1:n
            L(i,j) = min(i,j) / max(i,j);
        end
    end
end