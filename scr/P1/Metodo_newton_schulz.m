function Inversa = Metodo_newton_schulz(A,X_0,n,epsilon,delta)
X_1 = 2*X_0 - X_0*A*X_0;
contador=1;
m = size(A,1);
while (contador<n && (norm(eye(m)-A*X_1,"fro"))>delta && norm(X_1 - X_0,"fro")>epsilon)
    % a condição do contador garante que o programa termina quando se atingir o limite maximo de
    % iterações(ou antes). 
    % A condição do delta garante que, na norma de frobenius,o programa termina quando o residuo de associado a X_1 é menor do
    % que delta
    %A condição do epsilon garante que, na norma de frobenius, o programa
    %termina quando termos a diferença entre termos consecutivos é menor do
    %que epsilon
    X_0 = X_1;
    X_1 = 2*X_1 - X_1*A*X_1;
    contador = contador+1;
end
%as 2 linhas seguintes têm apenas o propósito de dar print
%de valores relevantes para a análise de resultados
contador          
norm(eye(m)-A*X_1,"fro")
norm(X_1 - X_0,"fro")
Inversa = X_1;
end