function mesh=fingermesh(hsize,L,H,tb,tt,wc,tw,x0,nch)
% FINGERMESH  structured mesh of 4-node elements of a soft pneumatic finger (FHLN20 Project 2, 2026)
%
%   mesh=fingermesh(hsize)                          the finger of the project, element size hsize [m]
%   mesh=fingermesh(hsize,L,H,tb,tt,wc,tw,x0,nch)   other dimensions
%
% The finger occupies 0<=x<=L, 0<=y<=H, is clamped at x=0 and has nch rectangular chambers
%   x0+k*(wc+tw) <= x <= x0+k*(wc+tw)+wc,  tb <= y <= H-tt   (k=0..nch-1)
% Defaults: L=0.1, H=0.02, tb=0.005, tt=0.002, wc=0.010, tw=0.002, x0=0.010, nch=6. All dimensions should be
% multiples of hsize. The output is a struct with the same variables as finger_h10.mat (CALFEM style):
%   Coord (nnode x 2), Dof (nnode x 2), Edof (nel x 9), Ex, Ey (nel x 4), bc (clamped left end, [dof 0]),
%   pedge (nedge x 2)  node pairs of the chamber walls, oriented so that the body lies to the LEFT when going
%                      from node 1 to node 2;  pedof (nedge x 4) the corresponding dofs [n1x n1y n2x n2y],
%   pchamber (1 x nedge) chamber number (0..nch-1) of each pressurised edge,
%   tipnode  node at (L,0); topnode node at (L,H); bottom_nodes, top_nodes nodes on y=0 and y=H (left to right),
%   L, H, t (=1), hsize, nch, tb, tt, wc, tw, x0
% The variables are stored in a file with  save('finger_new.mat','-struct','mesh')
if nargin<1, hsize=0.001; end
if nargin<2, L=0.1; end
if nargin<3, H=0.02; end
if nargin<4, tb=0.005; end
if nargin<5, tt=0.002; end
if nargin<6, wc=0.010; end
if nargin<7, tw=0.002; end
if nargin<8, x0=0.010; end
if nargin<9, nch=6; end
nx=round(L/hsize); ny=round(H/hsize);
xs=linspace(0,L,nx+1); ys=linspace(0,H,ny+1);
nid=reshape(1:(nx+1)*(ny+1),ny+1,nx+1);            % node (i,j), i=1..nx+1, j=1..ny+1  ->  (i-1)*(ny+1)+j
[X,Y]=ndgrid(xs,ys); X=X'; Y=Y';                   % X(j,i)=xs(i), Y(j,i)=ys(j)
conn=zeros(nx*ny,4); cx=zeros(nx*ny,1); cy=cx; e=0;
for i=1:nx
  for j=1:ny
    e=e+1; conn(e,:)=[nid(j,i) nid(j,i+1) nid(j+1,i+1) nid(j+1,i)];
    cx(e)=0.5*(xs(i)+xs(i+1)); cy(e)=0.5*(ys(j)+ys(j+1));
  end
end
keep=true(nx*ny,1);                                % remove the elements inside the chambers
for k=0:nch-1
  xa=x0+k*(wc+tw);
  keep(cx>xa & cx<xa+wc & cy>tb & cy<H-tt)=false;
end
conn=conn(keep,:);
used=unique(conn(:)); new=zeros(numel(nid),1); new(used)=(1:numel(used))';
Coord=[X(used) Y(used)]; conn=new(conn);
nnode=size(Coord,1); nel=size(conn,1);
% pressurised edges: element edges that are used only once and are not on the outer boundary
E=zeros(4*nel,2);
for a=1:4
  E(a:4:end,:)=[conn(:,a) conn(:,mod(a,4)+1)];     % rows ordered element by element
end
[~,~,ic]=unique(sort(E,2),'rows'); cnt=accumarray(ic,1);
E=E(cnt(ic)==1,:);
tol=1e-9; xm=0.5*(Coord(E(:,1),1)+Coord(E(:,2),1)); ym=0.5*(Coord(E(:,1),2)+Coord(E(:,2),2));
inner=~(xm<tol | xm>L-tol | ym<tol | ym>H-tol);
pedge=E(inner,:); pchamber=floor((xm(inner)'-x0+tol)/(wc+tw));     % tol: the left wall of a chamber belongs to that chamber
Dof=[2*(1:nnode)'-1 2*(1:nnode)'];
Edof=[(1:nel)' zeros(nel,8)];
for a=1:4
  Edof(:,2*a:2*a+1)=Dof(conn(:,a),:);
end
Ex=reshape(Coord(conn,1),nel,4); Ey=reshape(Coord(conn,2),nel,4);
left=find(Coord(:,1)<tol); bcd=Dof(left,:)';
bc=[bcd(:) zeros(2*numel(left),1)];
bottom=find(Coord(:,2)<tol); [~,is]=sort(Coord(bottom,1)); bottom=bottom(is)';
top=find(Coord(:,2)>H-tol); [~,is]=sort(Coord(top,1)); top=top(is)';
[~,tipnode]=min(hypot(Coord(:,1)-L,Coord(:,2)));
[~,topnode]=min(hypot(Coord(:,1)-L,Coord(:,2)-H));
pedof=[Dof(pedge(:,1),:) Dof(pedge(:,2),:)];
mesh=struct('Coord',Coord,'Dof',Dof,'Edof',Edof,'Ex',Ex,'Ey',Ey,'bc',bc,'pedge',pedge,'pedof',pedof, ...
  'pchamber',pchamber,'tipnode',tipnode,'topnode',topnode,'bottom_nodes',bottom,'top_nodes',top, ...
  'L',L,'H',H,'t',1,'hsize',hsize,'nch',nch,'tb',tb,'tt',tt,'wc',wc,'tw',tw,'x0',x0);
