
function [S,M] = get_FEM_Mats(V,T)

    Nv = size(V,1);
    Nt = size(T,1);

    I = zeros(9*Nt,1);
    J = zeros(9*Nt,1);

    S_values = zeros(9*Nt,1);
    M_values = zeros(9*Nt,1);

    for k = 1:Nt

        tri = T(k,:);

        r1 = V(tri(1),:);
        r2 = V(tri(2),:);
        r3 = V(tri(3),:);

        E1 = r3-r2;
        E2 = r1-r3;
        E3 = r2-r1;

        A = 0.5*norm(cross(E1,E2));

        if A <= 0
            error('Degenerate triangle detected.');
        end

        E = [E1;
             E2;
             E3];

        Sk = (E*E.')/(4*A);

        Mk = (A/12)*[2 1 1;
                     1 2 1;
                     1 1 2];

        [rows,cols] = ndgrid(tri,tri);

        idx = (9*(k-1)+1):(9*k);

        I(idx) = rows(:);
        J(idx) = cols(:);

        S_values(idx) = Sk(:);
        M_values(idx) = Mk(:);

    end

    S = sparse(I,J,S_values,Nv,Nv);
    M = sparse(I,J,M_values,Nv,Nv);

end
