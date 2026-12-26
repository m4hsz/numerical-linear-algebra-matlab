function [Q,R] = householder(A)
    % Fatorização QR através de reflexões de Householder
    % Input:
    %   A-matriz m×n a fatorizar.
    % Output:
    %   Q-Matriz ortogonal
    %   R-matriz triangular superior
    % A função constrói sucessivamente reflexões de Householderque anulam
    % os elementos abaixo da diagonal principal de A, obtendo uma decomposição
    % da forma A = Q*R.

    [m,n] = size(A);
    % R começa por coincidir com A e será transformada numa
    % matriz triangular superior.
    R=A;
    % Q é inicializada como a matriz identidade e acumula
    % as reflexões ortogonais aplicadas
    Q=eye(m);

    % Aplicação das reflexões de Householder coluna a coluna

    for k=1:min(m-1,n)
        % Vetor correspondente à parte da coluna k que se pretende
        % transformar, anulando os elementos abaixo da diagonal
        x=R(k:m,k);
        alpha = sign(x(1))*norm(x);
        % Caso: x(1)=0.
        if alpha == 0
            alpha = norm(x);
        end
        % Construção do vetor de Householder
        v=x;
        v(1)=v(1)+alpha;
    
        v = v/norm(v);    % Normalizar. norm(v)!=0 para matriz Hilbert ou Lehmer
        % Aplicação da reflexão à submatriz restante de R
        R(k:m,k:n)=R(k:m,k:n) - 2*v*(v'*R(k:m,k:n));
        % Atualização da matriz ortogonal Q através da acumulação das reflexões
        Q(:,k:m)=Q(:,k:m) - 2*(Q(:,k:m)*v)*v';
    
    end

end