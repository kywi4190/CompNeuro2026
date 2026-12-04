clear; clc; close all;

S = load('results/sampled_results.mat');

P = S.P;
n = S.n;

% Include n=0 on a logarithmic axis
x = n+1;

colors = [0.10 0.35 0.70;
    0.80 0.35 0.08;
    0.10 0.50 0.32];

styles = {'-','--','-.'};

fig = figure('Position',[100 100 1050 340]);
theme(fig,'light');

t = tiledlayout(1,numel(P.etas), 'TileSpacing','compact','Padding','compact');

for i = 1:numel(P.etas)

    nexttile;
    hold on;

    for j = 1:numel(P.gammas)

        % Normalize each individual walk
        E = S.E_sampled(:,:,i,j);
        E = E./E(1,:);

        mu = mean(E,2);
        sd = std(E,0,2);

        % Shade one standard deviation across walks
        fill([x; flipud(x)], [max(0,mu-sd); flipud(mu+sd)], colors(j,:), ...
            'FaceAlpha',0.18, 'EdgeColor','none', 'HandleVisibility','off');

        % Mean recovery trajectory
        plot(x,mu,'Color',colors(j,:), 'LineStyle',styles{j}, ...
            'LineWidth',1.6, 'DisplayName',sprintf('\\gamma = %.2f',P.gammas(j)));

    end

    % Recovery threshold
    yline(P.threshold,'k:','HandleVisibility','off');

    set(gca,'XScale','log','FontSize',11);

    xlim([1 P.nSteps+1]);
    ylim([0 1.02]);

    % Display unshifted time values
    ticks = [0 10 100 1000];
    ticks = ticks(ticks <= P.nSteps);

    xticks(ticks+1);
    xticklabels(string(ticks));

    title(sprintf('\\eta = %.2f',P.etas(i)));

    if i == 1
        ylabel('Normalized error');
        legend('Location','southwest');
    end

    grid on;

end

xlabel(t,'Average updates per state (log scale of n+1)');

% Export figure
if ~exist('figures','dir')
    mkdir('figures');
end

exportgraphics(fig,'figures/fig5_sampled.pdf', 'ContentType','vector');
