%time = linspace(0.5,100,200);

time = (1:nstep)*h*1000;

balance1 = pressure_work_history - ...
           (KinE_tot + IntE_tot);

balance2 = pressure_work_history - ...
           (KinE_tot + work_history);

figure
hold on

plot(time,KinE_tot,'LineWidth',1.5)
plot(time,IntE_tot,'LineWidth',1.5)
plot(time,pressure_work_history,'LineWidth',1.5)
plot(time,work_history,'--','LineWidth',1.5)

xlabel('Time [ms]')
ylabel('Energy [J]')
title('Energy over time')

legend('Kinetic energy','Internal energy',...
       'Pressure work','Internal work')

grid on

figure
hold on

plot(time,balance1,'LineWidth',1.5)
plot(time,balance2,'LineWidth',1.5)

yline(0,'k--')

xlabel('Time [ms]')
ylabel('Energy residual [J]')
title('Energy balance')

legend('Wp - KinE - IntE',...
       'Wp - KinE - Wint')

grid on


figure

plot(time,counts)

xlabel('Time [ms]')
ylabel('Newton iterations')
title('Convergence behaviour')

grid on