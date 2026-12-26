function p = funcao_para_estimar_convergencia(A,X_0,k)
%o k que a função recebe como input é o número de iterações
%até o método convergir, valor esse que foi obtido na alínea d).
X_1 = 2*X_0 - X_0*A*X_0;
contador=1;
m = size(A,1);
while (contador<k-6)
     X_0 = X_1;
    X_1 = 2*X_1 - X_1*A*X_1;
    contador = contador+1;
end
%aplicou o metodo de newton schulz ate chegar às k-7-ésima iteração. Depois
%disto guarda as últimas 7 iterações, calcula as normas dos resíduos e
%aplica a fórmula através da função "auxiliar". Calcular os resíduos
%poderia ter sido feito de forma mais eficiente(por exemplo calculando o quadrado do resíduo anterior
% mas desta forma é mais evidente o que está realmente a acontecer e menos
% suscetível a erros de aproximação que resultados puramente teoricos(como
% R_{k+1} = (R_{k})^2).
a1 = X_1;
a2 = 2*a1 - a1*A*a1;
a3 = 2*a2 - a2*A*a2;
a4 = 2*a3 - a3*A*a3;
a5 = 2*a4 - a4*A*a4;
a6 = 2*a5 - a5*A*a5;
a7 = 2*a6 - a6*A*a6;
r1 = norm(eye(m) - A*a1,"fro");
r2 = norm(eye(m) - A*a2,"fro");
r3 = norm(eye(m) - A*a3,"fro");
r4 = norm(eye(m) - A*a4,"fro");
r5 = norm(eye(m) - A*a5,"fro");
r6 = norm(eye(m) - A*a6,"fro");
r7 = norm(eye(m) - A*a7,"fro");
p = auxiliar(r1,r2,r3,r4,r5,r6,r7);
end
