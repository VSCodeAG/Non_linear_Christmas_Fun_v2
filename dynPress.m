geom_task3;

plotSteps = [1 50 100 150 200];

scale = 10;

figure
tiledlayout(3,2);

ex0 = ex;
ey0 = ey;

r_tol = 10^(-6);
a_plot = zeros(nstep+1, 1);
P_plot = zeros(nstep+1, 1);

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

ux_tip = zeros(nstep+1, 1);
uy_tip = zeros(nstep+1, 1);
p_hist = zeros(nstep+1, 1);
counts = zeros(nstep, 1);
KinE_tot = zeros(nstep,1);
IntE_tot = zeros(nstep,1);
f_history = zeros(ndof,nstep);
a_history = zeros(ndof,nstep);
f_int = zeros(ndof,1);
work_history = zeros(nstep,1);
delta_a = zeros(ndof,1);
fp = zeros(ndof,1);
fp_old = zeros(ndof,1);
pressure_work_history = zeros(nstep,1);

work = 0;
pressure_work = 0;

M = zeros(ndof,ndof);
for elnr = 1:nelm
    indx = edof(elnr,2:end);
    ec = [ex0(elnr,:);ey0(elnr,:)];
    Me = cont2D4m(ec,t,rho);
    M(indx,indx) = M(indx,indx) + Me;
end

predictor = 3; %Constant  %2 = Newmark, 3 = Central difference

for step = 1:nstep
    a_old = a;
    fint_old = f_int;
    fp_old = fp;

    %new force level:
    if p < p_max
        p = p+p_inc;
    end

    % Predictor
    %delta_a_pred = h*vel + h^2*(0.5-beta)*acc;
    %a = a + delta_a_pred;
    %vel = vel + h*(1-gamma)*acc;
    %acc = zeros(ndof,1);

    vel_old = vel;
    acc_old = acc;

    if predictor == 1
        delta_a_pred = h*vel_old + h^2/2*acc_old;
        a = a_old + delta_a_pred;
        vel = vel_old + h*acc_old;

    elseif predictor == 2

        delta_a_pred = h*vel_old + ...
                   h^2*(0.5-beta)*acc_old;

        acc = zeros(ndof,1);
        a = a_old + delta_a_pred;

        vel = vel_old + h*((1-gamma)*acc_old + gamma*acc);

    elseif predictor == 3

        delta_a_pred = zeros(ndof,1);

        acc = -vel_old/(beta*h) ...
          - (0.5-beta)/beta*acc_old;
        a = a_old + delta_a_pred;

        vel = vel_old + h*((1-gamma)*acc_old + gamma*acc);

    end

    for elnr = 1:nelm
        indx = edof(elnr, 2:end);
        edinc = delta_a_pred(indx);

        ec = [ex(elnr,:); ey(elnr,:)];

        [F{elnr},Fbar{elnr},Jc(elnr,1)] = cont2D4Fbars(ec,edinc,F{elnr},Jc(elnr,1));
            

        ex(elnr,:) = ex(elnr,:) + edinc(1:2:end)'; %ta x koord
        ey(elnr,:) = ey(elnr,:) + edinc(2:2:end)'; %ta y koord

    end
    coord = coord + [delta_a_pred(1:2:end) delta_a_pred(2:2:end)];

    r = inf;
    count = 0;

    while norm(r) > r_tol 

        count = count +1;
        if count >= 200
            error('Ingen konvergens vid laststeg %d', step);
        end

        Kint = zeros(ndof, ndof);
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
        Kp = zeros(ndof, ndof);

        for edge_elnr = 1:size(pedge,1)
            nodes = pedge(edge_elnr,:);
            indx = pedof(edge_elnr,:);
            ec = coord(nodes,:)';
            fpe = pressureForce_u(ec,t,p);
            Kpe = pressureStiffness(t,p);


            fp(indx,1) = fp(indx,1) + fpe;
            Kp(indx,indx) = Kp(indx,indx) + Kpe;
        end

        Keff = Kint - Kp + c1*M;
        
        reff = fp-f_int-M*acc;
        r = reff(freeDofs);
        
        if norm(r) <= r_tol
            break
        end

        delta_a = zeros(ndof,1); %nollställ så inte våra förbestämmda displacements adderas dubbelt

        Keff = sparse(Keff);
        delta_a(freeDofs) = Keff(freeDofs, freeDofs)\r;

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
        vel = vel + c4*delta_a;
        acc = acc + c1*delta_a;
        
    end
    counts(step) = count-1;
    %ENERGY
    KinE_tot(step) = 0;
    IntE_tot(step) = 0;

    for elnr = 1:nelm
        indx = edof(elnr, 2:end);
        ec0 = [ex0(elnr,:); ey0(elnr,:)];
        vel_e = vel(indx);
        Me = cont2D4m(ec0,t,rho);
        [KinE,IntE] = cont2D4uEnergy(ec0,vel_e,Me,Fbar{elnr},mpara,Jc(elnr,1),t);

        KinE_tot(step) = KinE_tot(step) + KinE;
        IntE_tot(step) = IntE_tot(step) + IntE;
    end

    a_history(:,step) = a;

    work = work + 1/2*(f_int + fint_old)'*(a-a_old);
    work_history(step) = work;
    pressure_work = pressure_work + 1/2*(fp + fp_old)'*(a-a_old);
    pressure_work_history(step) = pressure_work;

    
    a_plot(step+1) = -a(dof(topnode,2));
    P_plot(step+1) = fp(dof(topnode,2));

    if ismember(step,plotSteps)

        nexttile

        ex_plot = ex0 + scale*(ex-ex0);
        ey_plot = ey0 + scale*(ey-ey0);

        eldraw2(ex_plot,ey_plot,[1,4,0]);

        axis equal
        xlabel('x [m]')
        ylabel('y [m]')

        title(sprintf(['Total load: %g N. ' ...
            'Magnification: %g, dt: %g s'], ...
            P_plot(step),scale,dt));
    end
    step
end

W_tot = KinE_tot + IntE_tot;

%%

figure
plot(time,a_plot(:)*1e3,'b-','LineWidth',1.5)

xlabel('Displacement [mm]')
ylabel('Force [N]')
title('Force-displacement curve for dof 96')

%legend(sprintf('df:%g dt:%g',df,dt))
grid on


