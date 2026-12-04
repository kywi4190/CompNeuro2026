clear; clc; close all;

S = load('results/sampled_results.mat');

P = S.P;
n = S.n;

x = (1:P.N)-(floor(P.N/2)+1);

Fmean = mean(S.F_default,3);
Amean = mean(S.A_default,2);

snapshot = min(100,P.nSteps);

% Plot adaptation and asymmetry
fig = figure('Position',[100 100 920 340]);
theme(fig,'light');

tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

%% Panel (a): Place field adaptation

nexttile;
hold on;

plot(x,Fmean(:,1),'Color',[0.75 0.20 0.20], 'LineWidth',1.6);

plot(x,Fmean(:,snapshot+1),'Color',[0.80 0.45 0.05], 'LineWidth',1.6);

plot(x,Fmean(:,end),'Color',[0.10 0.35 0.70], 'LineWidth',1.6);

plot(x,S.F_new,'k--','LineWidth',1.4);

legend('Initial',sprintf('n = %d',snapshot), sprintf('n = %d',P.nSteps),'Exact new SR', 'Location','best');

xlabel('Position relative to encoded state');
ylabel('SR place field activity');

title('(a) Place field adaptation');

xlim([-30 30]);

grid on;
set(gca,'FontSize',11);

%% Panel (b): Place field asymmetry

nexttile;
hold on;

% Individual walks
plot(n,S.A_default,'Color',[0.78 0.78 0.78], 'HandleVisibility','off');

% Mean across walks
plot(n,Amean,'Color',[0.10 0.35 0.70], 'LineWidth',1.8);

yline(S.A_old,'--','Color',[0.75 0.20 0.20]);
yline(S.A_new,'k--');
yline(0,'k:','HandleVisibility','off');

legend('Sampled mean','Old SR','New SR', 'Location','best');

xlabel('Average updates per state');
ylabel('Mean signed distance (states)');

title('(b) Place field asymmetry');

xlim([0 min(1000,P.nSteps)]);

grid on;
set(gca,'FontSize',11);

%% Export figure

if ~exist('figures','dir')
    mkdir('figures');
end

exportgraphics(fig,'figures/fig3_reversal.pdf', 'ContentType','vector');