function stress = stressMater2D2(flag, mpara, defgrad)
E = mpara(1);
nu = mpara(2);
my = E/(2*(1+nu));

Kbulk = E/(3*(1-2*nu));

stress = cell(4,1);

for gp = 1:4
    defgradgp = defgrad{gp};

    F = [defgradgp(1) defgradgp(2);
     defgradgp(3) defgradgp(4)];

    C = F'*F;
    J = det(F);

    Cinv = eye(2)/C;

    stressgp = Kbulk/2*(J^2-1)*Cinv + my*J^(-2/3)*(eye(2) - (trace(C)+1)/3*Cinv);

    tau = F*stressgp*F';

    stress{gp} = [stressgp(1,1); stressgp(2,2); stressgp(1,2)];

    if flag == 2
        stress{gp} = [tau(1,1); tau(2,2); tau(1,2)];
    end

    if flag == 3
        stress{gp} = 1/J*[tau(1,1); tau(2,2); tau(1,2)];
    end
end

end