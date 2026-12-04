clear; clc;

N = 25;
gamma = 0.95;
center = [10, 13];
wallX = 12;
wallTop = 18;

[X,Y] = meshgrid(1:N,1:N);
r2 = (X(:)-center(1)).^2 + (Y(:)-center(2)).^2;
j = sub2ind([N,N],center(2),center(1));
T0 = gridTransition(N,wallX,wallTop,false);
T1 = gridTransition(N,wallX,wallTop,true);
e = sparse(j,1,1,N*N,1);
A0 = speye(N*N)-gamma*T0;
A1 = speye(N*N)-gamma*T1;
sr0 = A0\e;
sr1 = A1\e;

msd = sum(r2.*sr0)/sum(sr0);
widthError = @(s) sum(r2.*exp(-r2/(2*s^2)))/sum(exp(-r2/(2*s^2)))-msd;
sigma = fzero(widthError,[0.05,10*N]);
gaussian = exp(-r2/(2*sigma^2));
d0 = bfsDistance(T0,j);
d1 = bfsDistance(T1,j);
geo0 = exp(-d0.^2/(2*sigma^2));
geo1 = exp(-d1.^2/(2*sigma^2));

assert(max(abs(full(sum(T0,2))-1)) < 1e-12);
assert(max(abs(full(sum(T1,2))-1)) < 1e-12);
assert(norm(T0-T0','fro') < 1e-12 && norm(T1-T1','fro') < 1e-12);
assert(norm(A0*sr0-e,inf) < 1e-10 && norm(A1*sr1-e,inf) < 1e-10);
assert(all(isfinite(d1)) && all(d1 >= d0));
assert(abs(widthError(sigma)) < 1e-8);
assert(min([sr0;sr1]) > -1e-12);
for y = 1:wallTop
    a = sub2ind([N,N],y,wallX);
    b = sub2ind([N,N],y,wallX+1);
    assert(T1(a,b) == 0 && T1(b,a) == 0);
end

fields = {gaussian,geo0,sr0,gaussian,geo1,sr1};
names = {'(a) Gaussian: no wall','(b) Geodesic: no wall', ...
    '(c) SR: no wall','(d) Gaussian: wall','(e) Geodesic: wall', ...
    '(f) SR: wall'};
fig = figure('Color','w','Units','inches','Position',[1,1,10,6.4], ...
    'Renderer','painters');
t = tiledlayout(fig,2,3,'TileSpacing','compact','Padding','compact');
colormap(fig,parula(256));
for k = 1:6
    ax = nexttile(t);
    f = fields{k}/max(fields{k});
    imagesc(ax,1:N,1:N,reshape(f,N,N));
    set(ax,'YDir','normal','FontName','Helvetica','FontSize',10, ...
        'LineWidth',0.75,'TickDir','in','Box','on','Layer','top');
    axis(ax,'image');
    xlim(ax,[0.5,N+0.5]); ylim(ax,[0.5,N+0.5]);
    xticks(ax,[1,5,10,15,20,25]); yticks(ax,[1,5,10,15,20,25]);
    clim(ax,[0,1]);
    hold(ax,'on');
    if k > 3
        plot(ax,[wallX+0.5,wallX+0.5],[0.5,wallTop+0.5], ...
            'k-','LineWidth',2.2);
    end
    plot(ax,center(1),center(2),'wo','MarkerSize',5, ...
        'LineWidth',1.1,'MarkerFaceColor','none');
    title(ax,names{k},'FontSize',11,'FontWeight','bold');
    xlabel(ax,'x (states)'); ylabel(ax,'y (states)');
end
cb = colorbar(ax);
cb.Layout.Tile = 'east';
cb.Ticks = 0:0.2:1;
cb.FontName = 'Helvetica'; cb.FontSize = 10;
cb.Label.String = 'Peak-normalized activity';
cb.Label.FontSize = 11;

drawnow;
scriptDirectory = fileparts(mfilename('fullpath'));
if isempty(scriptDirectory), scriptDirectory = pwd; end
outputFile = fullfile(scriptDirectory,'fig2_barrier.pdf');
exportgraphics(fig,outputFile,'ContentType','vector','BackgroundColor','white');
fprintf('Grid: %d x %d; gamma = %.2f; encoded state = (%d,%d)\n', ...
    N,N,gamma,center(1),center(2));
fprintf('Matched Gaussian sigma = %.6f states; baseline SR MSD = %.6f states^2\n', ...
    sigma,msd);
fprintf('Wall: x = %.1f, y = 0.5 to %.1f\n',wallX+0.5,wallTop+0.5);
fprintf('Each map is divided by its own peak; all color limits are [0,1].\n');
fprintf('Exported: %s\n',outputFile);

function T = gridTransition(N,wallX,wallTop,withWall)
    directions = [1,0;-1,0;0,1;0,-1];
    rows = zeros(4*N*N,1); cols = rows;
    count = 0;
    for x = 1:N
        for y = 1:N
            a = sub2ind([N,N],y,x);
            for d = 1:4
                xx = x+directions(d,1); yy = y+directions(d,2);
                blocked = xx < 1 || xx > N || yy < 1 || yy > N;
                if withWall && yy == y && y <= wallTop
                    blocked = blocked || (min(x,xx) == wallX && max(x,xx) == wallX+1);
                end
                if blocked
                    b = a;
                else
                    b = sub2ind([N,N],yy,xx);
                end
                count = count+1;
                rows(count) = a; cols(count) = b;
            end
        end
    end
    T = sparse(rows,cols,0.25*ones(size(rows)),N*N,N*N);
end

function distance = bfsDistance(T,source)
    n = size(T,1);
    distance = inf(n,1); distance(source) = 0;
    queue = zeros(n,1); queue(1) = source;
    head = 1; tail = 1;
    while head <= tail
        a = queue(head); head = head+1;
        neighbors = find(T(a,:));
        for b = neighbors
            if isinf(distance(b))
                distance(b) = distance(a)+1;
                tail = tail+1; queue(tail) = b;
            end
        end
    end
end
