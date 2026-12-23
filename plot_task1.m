function results = plot_task1(recompute)
% Kör plot_task1 i mappen med era element-, material- och tryckrutiner.
% plot_task1(true) räknar om efter ändringar i rutiner eller parametrar.
% Beräkningsdelen är anpassad från pressure.m. geom.m och pressure.m
% körs inte, eftersom geom.m tömmer arbetsytan och låser nu och h.
if nargin < 1, recompute = false; end
nuList = [0.3 0.45 0.49 0.499];
hList = [0.001 0.0005];
out = fullfile(pwd,'task1_results');
if ~isfolder(out), mkdir(out); end
results = cell(4,2,2);
for mode = 1:2
    for j = 1:2
        for i = 1:4
            nu = nuList(i); h = hList(j);
            name = sprintf('nu%03d_h%02d_Kp%d',round(1000*nu),round(1e4*h),mode==1);
            file = fullfile(out,[name '.mat']);
            if isfile(file) && ~recompute
                data = load(file,'s');
                s = data.s;
            else
                fprintf('\n%s\n',name);
                s = solveCase(nu,h,mode==1);
                save(file,'s');
            end
            results{i,j,mode} = s;
            if s.done < 25
                warning('%s stopped at %g kPa. %s',name,2*(s.done+1),s.reason);
            end
        end
    end
    if mode == 1
        plotResponse(results,nuList,hList,out);
    end
end
plotCounts(results,nuList,hList,out);
fprintf('Output folder: %s\n',out);
end

function s = solveCase(nu,h,useKp)
mesh = fingermesh(h);
coord = mesh.Coord; dof = mesh.Dof; edof = mesh.Edof(:,2:end);
nelm = size(edof,1); ndof = max(dof(:)); t = mesh.t;
free = setdiff((1:ndof)',mesh.bc(:,1));
a = zeros(ndof,1);
mpara = [1e6 nu];
F = repmat({repmat({[1;0;0;1]},4,1)},nelm,1);
s.p_hist = (0:2000:50000)';
s.ux_tip = nan(26,1); s.uy_tip = nan(26,1);
s.ux_tip(1) = 0; s.uy_tip(1) = 0;
s.counts = nan(25,1); s.done = 0; s.reason = '';
s.xy = nan(size(coord,1),2,26); s.xy(:,:,1) = coord;
s.faces = edof(:,2:2:end)/2; % fingermesh numrerar y-frihetsgraderna 2,4,...
s.tip = mesh.tipnode;
% Ke(:) staplar kolumner. Förbered motsvarande globala index en gång.
rows = repmat(edof,1,8)';
cols = repelem(edof,1,8)';
values = zeros(64,nelm);
edges = mesh.pedof;
Kp1 = sparse(ndof,ndof);
if useKp
    k = pressureStiffness(t,1);
    Kp1 = sparse(reshape(repmat(edges,1,4)',[],1), ...
        reshape(repelem(edges,1,4)',[],1),repmat(k(:),size(edges,1),1),ndof,ndof);
end
for step = 1:25
    p = s.p_hist(step+1);
    % count räknar lösta Newtonkorrektioner, inte sista residualkontrollen.
    for count = 0:200
        fint = zeros(ndof,1);
        for e = 1:nelm
            idx = edof(e,:);
            ec = coord(s.faces(e,:),:)';
            stress = stressMater2D2(3,mpara,F{e});
            D = dMater2D2(2,mpara,F{e});
            Ke = cont2D4ue(ec,t,D,stress);
            fe = cont2D4uf(ec,t,stress);
            values(:,e) = Ke(:);
            fint(idx) = fint(idx) + fe(:);
        end
        % Trycket följer den aktuella geometrin även i körningen utan Kp.
        fp = zeros(ndof,1);
        for edge = 1:size(edges,1)
            idx = edges(edge,:);
            fpe = pressureForce_u(coord(mesh.pedge(edge,:),:)',t,p);
            fp(idx) = fp(idx) + fpe(:);
        end
        r = fp(free)-fint(free);
        if norm(r) <= 1e-6, break; end
        if count == 200 || ~all(isfinite(r)) || ~isreal(r)
            s.reason = 'No convergence or invalid residual.'; return
        end
        K = sparse(rows(:),cols(:),values(:),ndof,ndof) - p*Kp1;
        da = zeros(ndof,1);
        da(free) = K(free,free)\r;
        if ~all(isfinite(da)) || ~isreal(da)
            s.reason = 'Invalid displacement increment.'; return
        end
        for e = 1:nelm
            ec = coord(s.faces(e,:),:)';
            F{e} = cont2D4us(ec,da(edof(e,:)),F{e});
            for gp = 1:4
                v = F{e}{gp};
                assert(numel(v)==4,'cont2D4us must return four components per Gauss point.');
                J = v(1)*v(4)-v(2)*v(3);
                if ~isfinite(J) || J <= 0
                    s.reason = sprintf('Invalid J in element %d.',e); return
                end
            end
        end
        a = a + da;
        coord = mesh.Coord + a(dof);
    end
    s.done = step;
    s.counts(step) = count;
    s.ux_tip(step+1) = a(dof(mesh.tipnode,1));
    s.uy_tip(step+1) = a(dof(mesh.tipnode,2));
    s.xy(:,:,step+1) = coord;
    fprintf('%2d kPa, %d corrections, uy = %.4f mm\n',p/1000,count,1e3*s.uy_tip(step+1));
end
end

function plotResponse(R,nu,h,out)
C = [0 .32 .62; .85 .32 .05; .01 .52 .39; .52 .25 .68];
style = {'--','-'};
fig = canvas('Tip displacement',1120,520);
tl = tiledlayout(1,2,'TileSpacing','compact');
summary = zeros(8,5);
for panel = 1:2
    nexttile; hold on; grid on
    for j = 1:2
        for i = 1:4
            s = R{i,j,1};
            y = -1000*s.uy_tip;
            if panel == 2, y = 1000*s.ux_tip; end
            plot(s.p_hist/1000,y,style{j},'Color',C(i,:),'LineWidth',1.8, ...
                'DisplayName',sprintf('\\nu = %g, h = %g mm',nu(i),1000*h(j)));
            summary(2*i-2+j,:) = [nu(i),1000*h(j),1000*s.ux_tip(end), ...
                -1000*s.uy_tip(end),sum(s.counts)];
        end
    end
    xlabel('Pressure p [kPa]'); xlim([0 50])
    if panel == 1
        ylabel('-u_y [mm]'); title('Downward tip displacement')
        lg = legend('NumColumns',4); lg.Layout.Tile = 'south';
    else
        ylabel('u_x [mm]'); title('Horizontal tip displacement')
    end
end
title(tl,'Task 1  |  Tip at (L,0) with K_p')
writeFig(fig,out,'tip_displacement');
T = array2table(summary,'VariableNames',{'nu','h_mm','ux50_mm','minus_uy50_mm','totalCorrections'});
disp(T); writetable(T,fullfile(out,'tip_50kPa.csv'));
% En rad per nu, samma skala och verklig deformation i varje panel.
for j = 1:2
    fig = canvas('Finger deformation',1400,950);
    tl = tiledlayout(4,4,'TileSpacing','compact','Padding','compact');
    lo = [0 0]; hi = [100 20];
    for i = 1:4
        s = R{i,j,1};
        xy = 1e3*s.xy(:,:,1:s.done+1);
        lo = min(lo,min(min(xy,[],3),[],1));
        hi = max(hi,max(max(xy,[],3),[],1));
    end
    for i = 1:4
        s = R{i,j,1};
        for p = [0 10 30 50]
            nexttile; hold on
            if p <= 2*s.done
                xy = 1000*s.xy(:,:,1+p/2);
                patch('Faces',s.faces,'Vertices',xy,'FaceColor',C(i,:), ...
                    'EdgeColor','none');
                plot(xy(s.tip,1),xy(s.tip,2),'ko','MarkerFaceColor','w','MarkerSize',4);
            else
                text(5,5,'No converged solution');
            end
            axis equal; xlim([lo(1)-3 hi(1)+3]); ylim([lo(2)-3 hi(2)+3]);
            if i == 1, title(sprintf('%g kPa',p)); end
            if p == 0, ylabel(sprintf('\\nu = %g',nu(i))); else, yticks([]); end
            if i < 4, xticks([]); end
        end
    end
    title(tl,sprintf('Finger deformation   |   h = %g mm   |   true scale',1000*h(j)))
    xlabel(tl,'x [mm]'); ylabel(tl,'y [mm]');
    writeFig(fig,out,sprintf('finger_h%02d',round(1e4*h(j))));
end
end

function plotCounts(R,nu,h,out)
fig = canvas('Newton iterations',1250,800);
tl = tiledlayout(2,2,'TileSpacing','compact');
data = zeros(200,5);
colors = [0 .32 .62; .83 .30 .04];
styles = {'-o','--s'};
for i = 1:4
    nexttile; hold on; grid on
    for j = 1:2
        a = R{i,j,1}; b = R{i,j,2}; p = a.p_hist(2:end)/1000;
        ix = (2*i+j-3)*25+(1:25);
        data(ix,:) = [repmat([nu(i),1000*h(j)],25,1),p,a.counts,b.counts];
        for mode = 1:2
            s = R{i,j,mode};
            label = 'with'; if mode == 2, label = 'without'; end
            plot(p,s.counts,styles{j},'Color',colors(mode,:),'MarkerSize',4, ...
                'LineWidth',1.3,'DisplayName',sprintf('%s K_p, h = %g mm',label,1000*h(j)));
        end
    end
    title(sprintf('\\nu = %g',nu(i))); xlim([0 51]);
    xlabel('Pressure p [kPa]'); ylabel('Newton corrections per step');
    if i == 1
        lg = legend('NumColumns',4); lg.Layout.Tile = 'south';
    end
end
title(tl,'Task 1  |  Effect of pressure load stiffness')
writeFig(fig,out,'iterations');
T = array2table(data,'VariableNames',{'nu','h_mm','p_kPa','with_Kp','without_Kp'});
writetable(T,fullfile(out,'iterations.csv'));
end

function fig = canvas(name,w,h)
fig = figure('Name',name,'Color','w','Position',[40 50 w h]);
end

function writeFig(fig,out,name)
exportgraphics(fig,fullfile(out,[name '.png']),'Resolution',300);
exportgraphics(fig,fullfile(out,[name '.pdf']),'ContentType','vector');
end
