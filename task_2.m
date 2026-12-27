geom;

ex0 = ex;
ey0 = ey;

r_tol = 10^(-6);
P_plot = zeros(nstep, 1);
a_plot = zeros(nstep, 1);

F = cell(nelm, 1);
Fbar = cell(nelm,1);
Jc = ones(nelm,1);

for elnr = 1:nelm
    F{elnr} = cell(4,1);
    Fbar{elnr} = cell(4,1);
    for gp = 1:4
        F{elnr}{gp} = [1;0;0;1];
        Fbar{elnr}{gp} = [1;0;0;1];
    end
end

a = zeros(ndof,1);
ux_tip = zeros(nstep+1, 1);
uy_tip = zeros(nstep+1, 1);
p_hist = zeros(nstep+1, 1);
counts = zeros(nstep, 1);

for step = 1:nstep
    %new force level:
   
    p = p+p_inc;

    r = inf;
    count = 0;

    while norm(r) > r_tol 

        count = count +1;
        if count >= 200
            error('Ingen konvergens vid laststeg %d', step);
        end
        
        Kint = sparse(ndof, ndof);
        f_int = zeros(ndof,1);
        %assemble with new displacement
        for elnr = 1:nelm
            indx = edof(elnr, 2:end); %vilka dofs har detta element
            ec = [ex(elnr,:); ey(elnr,:)];
            defgradbar = Fbar{elnr};
            
            
            stress = stressMater2D2(3, mpara, defgradbar);
            D = dMater2D2(2, mpara, defgradbar);

            Ke = cont2D4Fbare(ec, t, D, stress);
            fe = cont2D4Fbarf(ec, t, stress);

            Kint(indx,indx) = Kint(indx,indx) + Ke;
            f_int(indx) = f_int(indx) + fe(:);
        end

        fp = zeros(ndof,1);
        Kp = sparse(ndof, ndof);

        for edge_elnr = 1:size(pedge,1)
            nodes = pedge(edge_elnr,:);
            indx = pedof(edge_elnr,:);
            ec = coord(nodes,:)';
            fpe = pressureForce_u(ec,t,p);
            Kpe = pressureStiffness(t,p);


            fp(indx,1) = fp(indx,1) + fpe;
            Kp(indx,indx) = Kp(indx,indx) + Kpe;
        end

        K = Kint - Kp;

        %K = 1/2*(K+K'); 
                
        r = fp(freeDofs)-f_int(freeDofs);
        
        if norm(r) <= r_tol
            break
        end

        delta_a = zeros(ndof,1); %nollställ så inte våra förbestämmda displacements adderas dubbelt

        
        delta_a(freeDofs) = K(freeDofs, freeDofs)\r;
       
        
        coord = coord + [delta_a(1:2:end) delta_a(2:2:end)];

        %uppdatera F och ex, ey koordinater för alla element, nu med
        %delta_a för de fria
        for elnr = 1:nelm
            indx = edof(elnr, 2:end);
            edinc = delta_a(indx);

            ec = [ex(elnr,:); ey(elnr,:)];

            [F{elnr},Fbar{elnr},Jc(elnr,1)] = cont2D4Fbars(ec,edinc,F{elnr},Jc(elnr,1));
            

            ex(elnr,:) = ex(elnr,:) + edinc(1:2:end)'; %ta x koord
            ey(elnr,:) = ey(elnr,:) + edinc(2:2:end)'; %ta y koord

        end  

        a = a + delta_a;
        
    end
    %P_plot(step) = sum(fp(1:2:end));
    %a_plot(step) = a(33);
    p_hist(step+1) = p;
    ux_tip(step+1) = a(dof(tipnode,1));
    uy_tip(step+1) = a(dof(tipnode,2));
    counts(step) = count;
    step
end
%%

figure
patch(ex0'*1000,ey0'*1000,'k','EdgeColor', 'r')
xlabel('x [mm]')
ylabel('y [mm]')
title('Initial Configuration')
axis equal

figure
patch(ex'*1000,ey'*1000,'k','EdgeColor', 'r')
xlabel('x [mm]')
ylabel('y [mm]')
title('Deformed Configuration at p_max = 30kPa, \nu = 0.49')
axis equal

figure
plot(p_hist/1000,-uy_tip*1000)
xlabel('Pressure p [kPa]')
ylabel('Displacement of tip node [mm]')
title('Displacement of tip node vs pressure, \nu=0.49')