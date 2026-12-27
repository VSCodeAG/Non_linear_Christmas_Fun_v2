clear

hsize = 0.001;
mesh = fingermesh(hsize);

coord = mesh.Coord;
dof = mesh.Dof;
edof = mesh.Edof;
ex = mesh.Ex;
ey = mesh.Ey;
bc = mesh.bc;
pedge = mesh.pedge;
pedof = mesh.pedof;
pchamber = mesh.pchamber;
tipnode = mesh.tipnode;
topnode = mesh.topnode;
bottom_nodes = mesh.bottom_nodes;
top_nodes = mesh.top_nodes;
L = mesh.L;
H = mesh.H;
t = mesh.t;
hsize = mesh.hsize;
nch = mesh.nch;
tb = mesh.tb;
tt = mesh.tt;
wc = mesh.wc;
tw = mesh.tw;
x0 = mesh.x0;

nelm = size(edof,1);
ndof = max(dof(:));

p = 0;
p_max = 30000;
p_inc = 30000/100;
%nstep = round(p_max/p_inc);
E = 1e6;
nu = 0.49;
mpara = [E,nu];
rho = 1100;
gamma = 1/2;
beta = 1/4;

% Time parameters
dt = 2e-3;
t_tot = 3e-1;
%dt = 1e-3;
h = dt;
nstep = t_tot/h; %t_tot/h

time = (0:nstep)*dt;

% Newmark constants
c1 = 1/(beta*dt^2);
c2 = 1/(beta*dt);
c3 = (1-2*beta)/(2*beta);

c4 = gamma/(beta*dt);
c5 = (gamma-beta)/beta;
c6 = dt*(gamma-2*beta)/(2*beta);

% Initial conditions
a = zeros(ndof,1);
vel = zeros(ndof,1);
acc = zeros(ndof,1);

prescribedDofs = bc(:,1); %hel första kollumnen i bc
freeDofs = setdiff((1:ndof)', prescribedDofs); %kollumnvektor med alla globala frihetsgrader jämförs med de frihetsgrader som har ett bc. De som inte finns med i prescribedDofs blir resultatet i freeDofs