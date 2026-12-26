function [vp] = potencias_inversas(A, v0, e)
    [L, U, P]=lu(A); % Fatorização PA=LU, onde P é a matriz de permutação
    x=v0 / norm(v0, inf);
    lambda_old=inf;
    lambda=0;         
    iter=0;

    while (abs(lambda-lambda_old)/max(abs(lambda), 1e-12)) >= e
        y= L\(P*x); % Resolução do sistema
        z= U \ y;
        [~, i]=max(abs(x)); % Garante que o denominador de lambda = z_i/x_i é o maior possível, evitanto divisões por zero
        lambda_old = lambda;
        lambda= z(i) / x(i);
        x= z/lambda;
        iter=iter+1;
    end

    fprintf('potencias_inversas convergiu na iteração %d.\n', iter);
    vp = abs(lambda);
end