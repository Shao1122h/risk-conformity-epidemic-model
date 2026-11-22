function Fig_CA_CN
% Figure 1: time-averaged infection prevalence and infection amplitude in
% the (C_A, C_N) plane, from direct simulation of the full system.
%
% Output: source_data/CA_CN_heatmap_simple_data.mat / .csv
%         generated_figures/CA_CN/CA_CN_heatmaps.fig / .pdf / .png
% With the saved data, only points that still need integration are run
% (see Section 2); afterwards the data are just plotted. Set
% recompute = true to rerun the whole scan.

%% 1. Parameters (Table 1; C_A and C_N are scanned)
par.beta    = 1.4;
par.gamma   = 0.3;
par.sigma_s = 0.3;
par.sigma_i = 0.25;
par.p       = 0.6;
par.kR      = 2;
par.kF      = 0.4;
par.CI      = 7;
par.CA      = 1.4;                  % baseline, marked by the D_0 line
par.CN      = 1.2;
par.BC      = 4.5;
par.alpha   = 0.7;

CA_values = linspace(1.00,1.80,81);
CN_values = linspace(0.80,1.60,81);
D0 = par.CN-par.CA;                 % baseline D = C_N - C_A

% Simulation settings
num.tailStart = 2400;               % transient discarded: t in [0, 2400]
num.tEnd      = 4000;               % first averaging window: [2400, 4000]
num.window    = 2000;               % length of each further window
num.maxEnd    = 256000;             % maximum integration time
num.nSamples  = 800;                % output samples per window
num.ampTol    = 1e-4;               % amplitudes below this are set to 0
num.relTol    = 0.01;               % relative change for convergence
opts      = odeset('RelTol',1e-6,'AbsTol',1e-8,'MaxStep',2,'NonNegative',1:7);
optsTight = odeset(opts,'RelTol',1e-8,'AbsTol',1e-10);  % for unconverged points
recompute = false;                  % true: rerun all 6561 points

% Files
rootDir = fileparts(mfilename('fullpath'));
sourceDir = fullfile(rootDir,'source_data');
figureDir = fullfile(rootDir,'generated_figures','CA_CN');
if ~exist(sourceDir,'dir'), mkdir(sourceDir); end
if ~exist(figureDir,'dir'), mkdir(figureDir); end
dataFile = fullfile(sourceDir,'CA_CN_heatmap_simple_data.mat');

%% 2. Compute or load the scan
% Pass 1 integrates each point with the standard tolerances until
% convergence or t = num.maxEnd. Pass 2 recalculates every point still
% without confirmed convergence once with the tighter tolerances.
% Data saved before num.maxEnd was raised to 256000 used t <= 16000. A
% converged point stops at the same time for any larger maximum, so only
% unconverged points are rerun to bring such data up to date.
nCN = numel(CN_values);
nCA = numel(CA_values);
if recompute || ~isfile(dataFile)
    Imean_map = zeros(nCN,nCA);
    AmpI_map = zeros(nCN,nCA);
    converged_map = false(nCN,nCA);
    retried_map = false(nCN,nCA);
    todo = true(nCN,nCA);
else
    S = load(dataFile);
    Imean_map = S.Imean_map;
    AmpI_map = S.AmpI_map;
    converged_map = S.converged_map;
    if isfield(S,'tMax'), tMax = S.tMax; else, tMax = 16000; end
    if isfield(S,'retried_map'), retried_map = S.retried_map; else, retried_map = false(nCN,nCA); end
    todo = ~converged_map & tMax<num.maxEnd;
end

if any(todo(:))
    fprintf('Pass 1 (standard tolerances): %d points\n',nnz(todo));
    [Imean_map,AmpI_map,converged_map] = scan_points(todo,Imean_map,AmpI_map, ...
        converged_map,par,CA_values,CN_values,num,opts);
    retried_map(todo) = false;
end
retry = ~converged_map & ~retried_map;
if any(retry(:))
    fprintf('Pass 2 (tighter tolerances): %d points\n',nnz(retry));
    [Imean_map,AmpI_map,converged_map] = scan_points(retry,Imean_map,AmpI_map, ...
        converged_map,par,CA_values,CN_values,num,optsTight);
    retried_map(retry) = true;
end
if any(todo(:)) || any(retry(:))
    tMax = num.maxEnd;
    save(dataFile,'Imean_map','AmpI_map','converged_map','retried_map','tMax', ...
        'CA_values','CN_values','par');
end
fprintf('Points recalculated with tighter tolerances: %d\n',nnz(retried_map));
fprintf('Points without confirmed convergence: %d of %d\n', ...
    nnz(~converged_map),numel(converged_map));

[CA_grid,CN_grid] = meshgrid(CA_values,CN_values);
T = table(CA_grid(:),CN_grid(:),Imean_map(:),AmpI_map(:),converged_map(:), ...
    retried_map(:),'VariableNames',{'CA','CN','Imean','AmpI','converged','retried'});
writetable(T,fullfile(sourceDir,'CA_CN_heatmap_simple_data.csv'));

%% 3. Plot
% Interpolation to a 400 x 400 grid smooths the display only; all reported
% values come from the 81 x 81 simulation grid.
CA_plot = linspace(CA_values(1),CA_values(end),400);
CN_plot = linspace(CN_values(1),CN_values(end),400);
[CA_fine,CN_fine] = meshgrid(CA_plot,CN_plot);
Imean_plot = interp2(CA_grid,CN_grid,Imean_map,CA_fine,CN_fine,'linear');
AmpI_plot = interp2(CA_grid,CN_grid,AmpI_map,CA_fine,CN_fine,'linear');

% Color maps interpolated from nine anchor colors
anchors_mean = [.07 .12 .42; .06 .27 .67; .08 .50 .82; .16 .70 .74; ...
    .44 .78 .44; .80 .77 .25; .90 .52 .20; .78 .22 .19; .48 .06 .15];
anchors_amp  = [.07 .12 .42; .06 .27 .67; .08 .50 .82; .16 .70 .74; ...
    .44 .78 .44; .83 .79 .25; .95 .57 .20; .86 .27 .20; .58 .08 .18];
cmap_mean = palette(anchors_mean);
cmap_amp  = palette(anchors_amp);

% Upper color limits rounded up to a multiple of 0.05
Imean_max = max(.05,.05*ceil(max(Imean_map(:))/.05));
AmpI_max  = max(.05,.05*ceil(max(AmpI_map(:))/.05));

fig = figure('Color','w','Position',[80 80 1080 460]);
tl = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
draw_heatmap(nexttile(tl,1),CA_plot,CN_plot,Imean_plot,cmap_mean,Imean_max, ...
    CA_values,CN_values,D0,'$(a)$','$\overline{I}$');
draw_heatmap(nexttile(tl,2),CA_plot,CN_plot,AmpI_plot,cmap_amp,AmpI_max, ...
    CA_values,CN_values,D0,'$(b)$','$A_{I}$');

savefig(fig,fullfile(figureDir,'CA_CN_heatmaps.fig'));
exportgraphics(fig,fullfile(figureDir,'CA_CN_heatmaps.pdf'),'ContentType','vector');
exportgraphics(fig,fullfile(figureDir,'CA_CN_heatmaps.png'),'Resolution',300);
fprintf('Figure saved to %s\n',figureDir);
end

%% ========================================================================
%  Simulation
%  ========================================================================

function [Imean_map,AmpI_map,converged_map] = scan_points(mask,Imean_map, ...
        AmpI_map,converged_map,par,CA_values,CN_values,num,opts)
% Simulate the grid points selected by mask (rows: C_N, columns: C_A) and
% overwrite their entries in the three maps.
ids = find(mask);
for k = 1:numel(ids)
    [j,i] = ind2sub(size(mask),ids(k));
    prm = par;
    prm.CN = CN_values(j);
    prm.CA = CA_values(i);
    [Imean_map(j,i),AmpI_map(j,i),converged_map(j,i)] = simulate_point(prm,num,opts);
    if mod(k,10)==0 || k==numel(ids)
        fprintf('  %d/%d points done\n',k,numel(ids));
    end
end
end

function [Imean,AmpI,converged] = simulate_point(par,num,opts)
% Integrate from a fixed initial state, discard the transient, then compare
% the mean and amplitude of I over successive windows. Converged when both
% change by at most relTol over two consecutive windows. The values of the
% last window are returned.
xR0 = 0.55; xF0 = 0.55; I0 = 0.08; M0 = 0.10;
y0 = [I0*par.p*(1-xR0); I0*par.p*xR0; ...
      I0*(1-par.p)*(1-xF0); I0*(1-par.p)*xF0; xR0; xF0; M0];
f = @(t,y) model_rhs(y,par);

[~,Y] = ode15s(f,[0 num.tailStart],y0,opts);
[t,Y] = ode15s(f,linspace(num.tailStart,num.tEnd,num.nSamples),Y(end,:)',opts);
[Imean,AmpI] = window_stats(t,Y);

stableWindows = 0;
converged = false;
for tNow = num.tEnd+num.window:num.window:num.maxEnd
    prevMean = Imean;
    prevAmp = AmpI;
    [t,Y] = ode15s(f,linspace(tNow-num.window,tNow,num.nSamples),Y(end,:)',opts);
    [Imean,AmpI] = window_stats(t,Y);

    meanChange = abs(Imean-prevMean)/max([abs(Imean),abs(prevMean),1e-6]);
    if AmpI<num.ampTol && prevAmp<num.ampTol
        ampChange = 0;                    % both windows at equilibrium
    else
        ampChange = abs(AmpI-prevAmp)/max([AmpI,prevAmp,num.ampTol]);
    end
    if meanChange<=num.relTol && ampChange<=num.relTol
        stableWindows = stableWindows+1;
    else
        stableWindows = 0;
    end
    if stableWindows>=2
        converged = true;
        break
    end
end
if AmpI<num.ampTol, AmpI = 0; end
end

function [Imean,AmpI] = window_stats(t,Y)
% Time-averaged infection (trapezoidal rule) and max - min of I.
I = sum(Y(:,1:4),2);
Imean = trapz(t,I)/(t(end)-t(1));
AmpI = max(I)-min(I);
end

function dydt = model_rhs(y,par)
% Full system (same equations as rhs in Plot_Fig2_5). States are clipped
% to their admissible ranges before evaluation.
InR = max(y(1),0); IaR = max(y(2),0);
InF = max(y(3),0); IaF = max(y(4),0);
xR = min(max(y(5),0),1);
xF = min(max(y(6),0),1);
M  = min(max(y(7),0),1);

Lambda = InR+InF+par.sigma_i*(IaR+IaF);
I = InR+IaR+InF+IaF;
Phi = par.p*xR+(1-par.p)*xF;
H = 1-(1-par.sigma_i)*Phi;
K = par.CI*(1-par.sigma_s);
uR = par.kR*xR*(par.CN+K*M*H);
vR = par.kR*(1-xR)*par.CA;
uF = par.kF*xF*(par.CN+par.BC*M*Phi);
vF = par.kF*(1-xF)*(par.CA+par.BC*M*(1-Phi));
SnR = par.p*(1-xR)-InR;      SaR = par.p*xR-IaR;
SnF = (1-par.p)*(1-xF)-InF;  SaF = (1-par.p)*xF-IaF;

dydt = [par.beta*Lambda*SnR-par.gamma*InR-uR*InR+vR*IaR; ...
        par.beta*par.sigma_s*Lambda*SaR-par.gamma*IaR+uR*InR-vR*IaR; ...
        par.beta*Lambda*SnF-par.gamma*InF-uF*InF+vF*IaF; ...
        par.beta*par.sigma_s*Lambda*SaF-par.gamma*IaF+uF*InF-vF*IaF; ...
        par.kR*xR*(1-xR)*(par.CN-par.CA+K*M*H); ...
        par.kF*xF*(1-xF)*(par.CN-par.CA+par.BC*M*(2*Phi-1)); ...
        par.alpha*(I-M)];
end

%% ========================================================================
%  Plotting
%  ========================================================================

function cmap = palette(anchors)
% 256-color map through equally spaced anchor colors.
cmap = interp1(linspace(0,1,size(anchors,1)),anchors,linspace(0,1,256),'pchip');
cmap = min(max(cmap,0),1);          % pchip may overshoot [0,1] slightly
end

function draw_heatmap(ax,x,y,Z,cmap,zmax,CA_values,CN_values,D0,titleText,cbLabel)
imagesc(ax,x,y,Z);
set(ax,'YDir','normal');
colormap(ax,cmap);
clim(ax,[0 zmax]);
xlim(ax,[CA_values(1) CA_values(end)]);
ylim(ax,[CN_values(1) CN_values(end)]);
axis(ax,'square');
box(ax,'on');
set(ax,'FontSize',11,'LineWidth',0.9,'Layer','top','TickDir','in', ...
    'TickLabelInterpreter','latex');
hold(ax,'on');
draw_D_lines(ax,CA_values,CN_values,D0);
xlabel(ax,'$C_A$','Interpreter','latex');
ylabel(ax,'$C_N$','Interpreter','latex');
title(ax,titleText,'Interpreter','latex','FontSize',13,'FontWeight','normal');
cb = colorbar(ax);
cb.TickLabelInterpreter = 'latex';
cb.Label.String = cbLabel;
cb.Label.Interpreter = 'latex';
cb.Label.FontSize = 13;
end

function draw_D_lines(ax,CA_values,CN_values,D0)
% Lines of constant D = C_N - C_A: baseline D0 (solid) and the two values
% of Figure 6 (dashed).
for D = [-0.3 D0 0.1]
    x1 = max(CA_values(1),CN_values(1)-D);
    x2 = min(CA_values(end),CN_values(end)-D);
    x = linspace(x1,x2,200);
    if abs(D-D0) < 1e-10
        plot(ax,x,x+D,'w-','LineWidth',1.6);
        label = sprintf('$D_0=%g$',D);
    else
        plot(ax,x,x+D,'w--','LineWidth',1.2);
        label = sprintf('$D=%g$',D);
    end
    fraction = 0.1;                  % label position along the line
    if D < D0, fraction = 0.32; end
    xt = x1+fraction*(x2-x1);
    text(ax,xt,xt+D,label,'Interpreter','latex','Color','w','FontSize',9, ...
        'Rotation',45,'HorizontalAlignment','left','VerticalAlignment','bottom');
end
end
