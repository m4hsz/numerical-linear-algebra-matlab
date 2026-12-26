function [vp] = potencias(A, v0, e)
    x=v0/norm(v0,inf); % Garantir que v0 cumpre ||x0||inf=1 -> ||v0||inf= max|v0_i|, i={1,...,n} ||x||inf= || (v0/||v0||inf) ||inf=1/||v0||inf * ||v0||inf=1
    lambda_old=inf; % Para entrar no ciclo
    lambda=0; % Definimos lambda=0 pois detA=!0. A não é singular teoricamente como condição do enunciado
    iter=0;

    while (abs(lambda-lambda_old)/max(abs(lambda), 1e-12)) >= e
        % Algoritmo: 
        z= A*x;
        [~, i]=max(abs(x)); % Garante que o denominador de lambda = z_i/x_i é o maior possível, evitanto divisões por zero
        lambda_old=lambda;
        lambda=z(i)/x(i);
        x=z/lambda;
        iter= iter+1;
    end

    fprintf('potencias convergiu na iteração %d.\n', iter);
    vp = lambda;
end