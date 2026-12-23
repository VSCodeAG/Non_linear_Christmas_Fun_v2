function Dijkl = pushforward(i, j, k, l, defgrad, D)

F = [defgrad(1) defgrad(2);
     defgrad(3) defgrad(4)];

Jac = det(F);

Dijkl = 0;

indx = [1 3;
        3 2];

for I = 1:2
    for J = 1:2
        for K = 1:2
            for L = 1:2
                Dijkl = Dijkl + F(i,I)*F(j,J)...
                    *D(indx(I,J),indx(K,L))*F(k,K)*F(l,L);
            end
        end
    end
end

Dijkl = 1/Jac*Dijkl;

end