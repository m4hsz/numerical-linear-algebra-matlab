function [nf] = normaf(S) 
% Esta função calcula a ||S||F pela definição da norma de Frobenius
    [m,n] = size(S);
    soma = 0;
    
    for i = 1:m
        for j = 1:n
            soma = soma + S(i,j)^2;
        end
    end
    
    nf = sqrt(soma);
end