function results = plot_task2(recompute)
% PLOT_TASK2  Tre figurer för statisk F-bar med följande trycklast.
% Kör plot_task2 i projektmappen. plot_task2(true) räknar om alla fall.
% Beräkningen följer task_2.m men tar h och nu som argument i stället
% för att köra geom.m. Alla längder och tryck i beräkningen är i SI.
if nargin < 1, recompute = false; end
nuList = [0.3 0.45 0.49 0.499];
hList = [1 0.5]*1e-3;
snapPa = [0 10 30 50]*1e3;
colors = [0 .32 .62; .85 .32 .05; 0 .52 .39; .52 .25 .68];
folder = fullfile(pwd,'task2_results');
if ~isfolder(folder), mkdir(folder); end
results = cell(4,2);

% Endast färdigkonvergerade fall sparas. Ändra till plot_task2(true)
% efter ändringar i elementrutinerna eller materialmodellen.
for j = 1:2
    for i = 1:4
        nu = nuList(i);
        h = hList(j);
        dp = 2000;
        if nu == 0.499 && h == 0.0005
            dp = 1000;
        end
        name = sprintf('Fbar_nu%03d_h%02d_dp%d.mat',round(1000*nu),round(1e4*h),dp);
        file = fullfile(folder,name);
        fprintf('F-bar, nu = %g, h = %g mm\n',nu,h*1000);
        if isfile(file) && ~recompute
            data = load(file,'s');
            s = data.s;
        else
            s = solveFbar(nu,h,dp,snapPa);
            save(file,'s');
        end
        results{i,j} = s;
    end
end

% Figur 1. Samma färg för samma nu i båda näten.
fig = newFigure('F-bar tip displacement',1200,570);
tl = tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
styles = {'--','-'};
for k = 1:2
    ax = nexttile(tl);
    hold(ax,'on'); grid(ax,'on')
    for j = 1:2
        for i = 1:4
            s = results{i,j};
            if k == 1
                u = -s.uy_tip;
            else
                u = s.ux_tip;
            end
            label = sprintf('\\nu = %g, h = %g mm',s.nu,s.h*1000);
            plot(ax,s.p_hist/1000,u*1000,styles{j},'Color',colors(i,:), ...
                'LineWidth',1.8,'DisplayName',label);
        end
    end
    xlim(ax,[0 50]); xlabel(ax,'Pressure p [kPa]');
    if k == 1
        ylabel(ax,'-u_y [mm]'); title(ax,'Downward tip displacement');
        lg = legend(ax,'NumColumns',4,'FontSize',10,'Interpreter','tex');
        lg.Layout.Tile = 'south';
    else
        ylabel(ax,'u_x [mm]'); title(ax,'Horizontal tip displacement');
    end
end
title(tl,'Task 2   |   F-bar   |   Tip at (L,0) with K_p');
savePlots(fig,folder,'displacement_pressure');

% Gemensamma axelgränser för alla 32 bilder, även vid stor böjning.
low = [0 0]; high = [100 20];
for n = 1:numel(results)
    xy = 1000*results{n}.xy;
    low = min(low,min(min(xy,[],3),[],1));
    high = max(high,max(max(xy,[],3),[],1));
end
files = {'finger_def_1','finger_def_05'};
for j = 1:2
    fig = newFigure('F-bar finger deformation',1280,920);
    tl = tiledlayout(4,4,'TileSpacing','compact','Padding','compact');
    for i = 1:4
        s = results{i,j};
        for k = 1:4
            ax = nexttile(tl);
            hold(ax,'on')
            xy = 1000*s.xy(:,:,k);
            patch(ax,'Faces',s.faces,'Vertices',xy,'FaceColor',colors(i,:), ...
                'EdgeColor','none');
            plot(ax,xy(s.tip,1),xy(s.tip,2),'ko','MarkerSize',5,...
                'MarkerFaceColor','w');
            axis(ax,'equal')
            xlim(ax,[low(1)-3 high(1)+3]); ylim(ax,[low(2)-3 high(2)+3]);
            if i == 1, title(ax,sprintf('%g kPa',snapPa(k)/1000)); end
            if k == 1
                ylabel(ax,sprintf('\\nu = %g',s.nu));
            else
                yticks(ax,[]);
            end
            if i < 4, xticks(ax,[]); end
        end
    end
    title(tl,sprintf('Task 2   |   F-bar finger deformation   |   h = %g mm   |   true scale',1000*hList(j)));
    xlabel(tl,'x [mm]'); ylabel(tl,'y [mm]');
    savePlots(fig,folder,files{j});
end
fprintf('Figurer och beräkningsdata sparade i %s\n',folder);
end

function s = solveFbar(nu,h,dp,snapPa)
mesh = fingermesh(h);
coord = mesh.Coord;
dof = mesh.Dof;
edof = mesh.Edof(:,2:end);
nelm = size(edof,1);
ndof = max(dof(:));
free = setdiff((1:ndof)',mesh.bc(:,1));
t = mesh.t;
mpara = [1e6 nu];
a = zeros(ndof,1);
F = repmat({repmat({[1;0;0;1]},4,1)},nelm,1);
Fbar = F;
Jc = ones(nelm,1);

s.nu = nu; s.h = h; s.tip = mesh.tipnode;
% Varje nod har frihetsgraderna [2*n-1, 2*n] i fingermesh.
s.faces = edof(:,2:2:end)/2;
s.p_hist = (0:dp:50000)';
s.ux_tip = zeros(size(s.p_hist));
s.uy_tip = zeros(size(s.p_hist));
s.counts = zeros(numel(s.p_hist)-1,1);
s.snapPa = snapPa;
s.xy = nan(size(coord,1),2,numel(snapPa));
s.xy(:,:,1) = coord;

% Förbered gles assemblering i samma ordning som Ke(:).
rows = repmat(edof,1,8)';
cols = repelem(edof,1,8)';
values = zeros(64,nelm);
% På en rak tvånodskant beror Kp bara på p och t. Kraften däremot
% beräknas på nytt från aktuella nodkoordinater i varje iteration.
Kp1 = sparse(ndof,ndof);
Kpe = pressureStiffness(t,1);
for edge = 1:size(mesh.pedge,1)
    idx = mesh.pedof(edge,:);
    Kp1(idx,idx) = Kp1(idx,idx) + Kpe;
end
for step = 1:numel(s.p_hist)-1
    p = s.p_hist(step+1);
    for count = 0:200
        fint = zeros(ndof,1);
        for e = 1:nelm
            idx = edof(e,:);
            ec = coord(s.faces(e,:),:)';
            stress = stressMater2D2(3,mpara,Fbar{e});
            D = dMater2D2(2,mpara,Fbar{e});
            Ke = cont2D4Fbare(ec,t,D,stress);
            fe = cont2D4Fbarf(ec,t,stress);
            values(:,e) = Ke(:);
            fint(idx) = fint(idx) + fe(:);
        end
        fp = zeros(ndof,1);
        for edge = 1:size(mesh.pedge,1)
            idx = mesh.pedof(edge,:);
            ec = coord(mesh.pedge(edge,:),:)';
            fpe = pressureForce_u(ec,t,p);
            fp(idx) = fp(idx) + fpe(:);
        end
        r = fp(free)-fint(free);
        if ~isreal(r) || any(~isfinite(r))
            error('Ogiltig residual vid p = %g kPa.',p/1000);
        end
        if norm(r) <= 1e-6, break; end
        if count == 200
            error('Ingen konvergens vid nu = %g, h = %g mm, p = %g kPa.',nu,h*1000,p/1000);
        end
        % Full osymmetrisk F-bar-tangent med tryckstyvhet.
        Kint = sparse(rows(:),cols(:),values(:),ndof,ndof);
        K = Kint - p*Kp1;
        da = zeros(ndof,1);
        da(free) = K(free,free)\r;
        if ~isreal(da) || any(~isfinite(da))
            error('Ogiltigt Newtonsteg vid p = %g kPa.',p/1000);
        end
        % Använd geometrin före korrigeringen och den verkliga F.
        for e = 1:nelm
            ec = coord(s.faces(e,:),:)';
            [F{e},Fbar{e},Jc(e)] = cont2D4Fbars(ec,da(edof(e,:)),F{e},Jc(e));
            if Jc(e)<=0 || ~isfinite(Jc(e)) || ~isreal([Fbar{e}{:}])
                error('Ogiltig deformation i element %d vid %g kPa.',e,p/1000);
            end
        end
        a = a + da;
        coord = mesh.Coord + a(dof);
    end
    s.counts(step) = count;
    s.ux_tip(step+1) = a(dof(s.tip,1));
    s.uy_tip(step+1) = a(dof(s.tip,2));
    k = find(snapPa == p,1);
    if ~isempty(k), s.xy(:,:,k) = coord; end
    fprintf('  %g kPa, %d Newtonkorrektioner\n',p/1000,count);
end
assert(all(isfinite(s.xy(:))),'En eller flera trycknivåer saknas.');
end

function fig = newFigure(name,w,h)
fig = figure('Name',name,'Color','w','Position',[40 50 w h], ...
    'DefaultAxesColor','w','DefaultAxesXColor','k','DefaultAxesYColor','k',...
    'DefaultTextColor','k','DefaultAxesFontSize',11);
end

function savePlots(fig,folder,name)
drawnow
exportgraphics(fig,fullfile(folder,[name '.png']),'Resolution',300,'BackgroundColor','white');
exportgraphics(fig,fullfile(folder,[name '.pdf']),'ContentType','vector','BackgroundColor','white');
end
