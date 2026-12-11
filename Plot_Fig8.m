function [fig,D] = Plot_Fig8
% Figure 8: Risk-independent conformity and infection outcomes (Case I).
% Computes and exports the figure and source data.
% Outcome codes: 1 = endemic corner, 2 = disease-free corner, 0 = unresolved.

%% Parameters and numerical settings

par.beta    = 0.90;
par.gamma   = 0.30;
par.sigma_s = 0.30;
par.sigma_i = 0.25;
par.p       = 0.20;
par.kR      = 2;
par.kF      = 0.4;
par.CI      = 7;
par.CA      = 1.4;
par.CN      = 1.2;
par.BC      = 4.5;
par.alpha   = 0.70;

% Initial conditions
par.xR0 = 0.05;
par.I0  = 0.01;
par.M0  = 0.01;

% Simulation settings
num.dt          = 0.2;
num.fineDt      = 0.1;
num.refineDt    = 0.05;
num.checkpoint  = 25;
num.maxTime     = 60000;
num.stateTol    = 1e-6;
num.residualTol = 1e-6;
num.nChecks     = 4;
num.plotDt      = 0.05;
D.par = par;
D.numerics = num;
D.b0 = linspace(0,0.65,66);
D.xF0 = linspace(0.05,0.995,96);
D.examples = [0,0.98; 0.40,0.98; 0.40,0.10];

%% Equilibria and stability conditions
% Disease-free corner (x_R,x_F) = (0,1).
assert(par.CA>par.CN && par.p<0.5, ...
    'The analytical threshold used here requires D<0 and p<1/2.');
D.b0Critical = (par.CA-par.CN)/(1-2*par.p);
D.invasionRatio = (par.beta/par.gamma)* ...
    (par.p+(1-par.p)*par.sigma_s*par.sigma_i);
assert(D.invasionRatio<1,'The plotted threshold requires R_0^{01}<1.');
[D.endemicPrevalence,D.endemicState] = endemic_at_corner(par);
D.diseaseFreeState = [zeros(4,1);0;1;0];

%% Outcome grid
[B0,XF] = meshgrid(D.b0,D.xF0);
b0 = B0(:).';
xF0 = XF(:).';
initial = initial_states(xF0,par);
fprintf('Computing %d grid points (dt = %.3g)...\n',numel(b0),num.dt);
[coarse,settleTime] = classify(initial,b0,par,D,num,num.dt);
coarseMap = reshape(coarse,size(B0));
D.validation.coarseOutcome = coarseMap;
D.validation.coarseSettleTime = reshape(settleTime,size(B0));

%% Time-step sensitivity analysis
% Refine near outcome interfaces and unresolved cells.
mask = interface_mask(coarseMap);
idx = find(mask(:)).';
code = coarse;
D.validation.fineTestMask = mask;
D.validation.fineOutcome = nan(size(B0));
D.validation.refinedOutcome = nan(size(B0));
D.validation.disagreementMask = false(size(B0));
D.validation.remainingDisagreementMask = false(size(B0));
if ~isempty(idx)
    fprintf('Checking %d interface/uncertain grid points (dt = %.3g)...\n', ...
        numel(idx),num.fineDt);
    [fine,tFine] = classify(initial(:,idx),b0(idx),par,D,num,num.fineDt);
    D.validation.fineOutcome(idx) = fine;
    different = fine~=coarse(idx) | fine==0;
    code(idx) = fine;
    settleTime(idx) = tFine;
    retry = idx(different);
    D.validation.disagreementMask(retry) = true;
    if ~isempty(retry)
        fprintf('Refining %d inconsistent/unresolved points (dt = %.3g)...\n', ...
            numel(retry),num.refineDt);
        [finer,tFiner] = classify(initial(:,retry),b0(retry),par,D,num,num.refineDt);
        D.validation.refinedOutcome(retry) = finer;
        % Require agreement between the two finer time steps for reclassification.
        agree = finer==fine(different) & finer~=0;
        code(retry) = 0;
        settleTime(retry) = NaN;
        code(retry(agree)) = finer(agree);
        settleTime(retry(agree)) = tFiner(agree);
        D.validation.remainingDisagreementMask(retry(~agree)) = true;
    end
end
D.outcome = reshape(code,size(B0));
D.settleTime = reshape(settleTime,size(B0));
D.validation.nFine = numel(idx);
D.validation.nRefined = nnz(D.validation.disagreementMask);
D.validation.nUnresolved = nnz(D.outcome==0);

%% Example outcome validation
% Classify the example trajectories at both finer time steps.
be = D.examples(:,1).';
xe = D.examples(:,2).';
Ye = initial_states(xe,par);
[exFine,tExFine] = classify(Ye,be,par,D,num,num.fineDt);
[exRef,tExRef] = classify(Ye,be,par,D,num,num.refineDt);
D.validation.exampleFineOutcome = exFine;
D.validation.exampleRefinedOutcome = exRef;
D.validation.exampleFineSettleTime = tExFine;
D.exampleOutcome = exRef;
D.exampleSettleTime = tExRef;
badExample = exFine~=exRef | exRef==0;
D.exampleOutcome(badExample) = 0;
D.exampleSettleTime(badExample) = NaN;
assert(isequal(D.exampleOutcome,[1 2 1]), ...
    'Example trajectories did not reproduce the expected outcomes at both finer steps.');
if any(D.outcome(:)==0)
    warning('Plot_Fig8:Unclassified', ...
        '%d grid points remain unresolved and are shown in gray.',nnz(D.outcome==0));
end

%% Example trajectories
D.time = (0:0.1:120).';
nEx = size(D.examples,1);
D.prevalence = zeros(numel(D.time),nEx);
D.xR = zeros(numel(D.time),nEx);
D.xF = zeros(numel(D.time),nEx);
D.M = zeros(numel(D.time),nEx);
Y = Ye;
for k = 1:numel(D.time)
    D.prevalence(k,:) = exp(Y(5,:));
    D.xR(k,:) = protection(Y(6,:));
    D.xF(k,:) = protection(Y(7,:));
    D.M(k,:) = Y(8,:);
    if k < numel(D.time)
        interval = D.time(k+1)-D.time(k);
        nSub = max(1,round(interval/num.plotDt));
        for j = 1:nSub
            Y = rk4_step(Y,be,par,interval/nSub);
        end
    end
end
D.Phi = par.p*D.xR+(1-par.p)*D.xF;
[D.examplePeak,D.examplePeakIndex] = max(D.prevalence,[],1);
D.examplePeakTime = D.time(D.examplePeakIndex).';
D.exampleMinimum = min(D.prevalence,[],1);

%% Numerical results
fprintf('B0 stability threshold = %.8f; R0^(01) = %.8f\n', ...
    D.b0Critical,D.invasionRatio);
fprintf('Endemic corner prevalence = %.8f\n',D.endemicPrevalence);
fprintf('Grid outcomes: endemic %d, disease-free %d, unresolved %d\n', ...
    nnz(D.outcome==1),nnz(D.outcome==2),nnz(D.outcome==0));
fprintf('Sensitivity check: %d tested, %d refined, %d unresolved after refinement.\n', ...
    D.validation.nFine,D.validation.nRefined, ...
    nnz(D.validation.remainingDisagreementMask));
for k = 1:nEx
    fprintf('Example %d: B0=%.2f, xF(0)=%.2f, outcome=%d, settling time=%.0f\n', ...
        k,D.examples(k,1),D.examples(k,2),D.exampleOutcome(k),D.exampleSettleTime(k));
end

%% Plotting and data export
fig = draw_figure(D);
write_figure_data(fig,D);
end

%% Equilibria and initial conditions

function [Istar,eq] = endemic_at_corner(par)
% Endemic corner (x_R,x_F) = (1,0), with zero switching flows.
p = par.p;
s = par.sigma_s;
g = par.gamma;
balance = @(q) par.beta*(p*par.sigma_i*s/(g+s*q)+(1-p)/(g+q))-1;
assert(balance(0)>0,'The target endemic corner does not admit invasion.');
q = fzero(balance,[0 par.beta]);
iAR = p*s*q/(g+s*q);
iNF = (1-p)*q/(g+q);
Istar = iAR+iNF;
eq = [0;iAR;iNF;0;1;0;Istar];
end

function Y = initial_states(xF0,par)
n = numel(xF0);
xR0 = repmat(par.xR0,1,n);
assert(all(xF0>0 & xF0<1) && par.xR0>0 && par.xR0<1, ...
    'The logit transformation requires strictly interior initial fractions.');
% Initial infection shares proportional to subgroup sizes.
Y = [par.p*(1-xR0); par.p*xR0; (1-par.p)*(1-xF0); (1-par.p)*xF0; ...
    repmat(log(par.I0),1,n); log(xR0./(1-xR0)); log(xF0./(1-xF0)); ...
    repmat(par.M0,1,n)];
end

%% Outcome classification

function mask = interface_mask(A)
% Mark outcome interfaces using four-neighbor adjacency.
mask = A==0;
h = A(:,1:end-1)~=A(:,2:end);
v = A(1:end-1,:)~=A(2:end,:);
mask(:,1:end-1) = mask(:,1:end-1) | h;
mask(:,2:end) = mask(:,2:end) | h;
mask(1:end-1,:) = mask(1:end-1,:) | v;
mask(2:end,:) = mask(2:end,:) | v;
% Include neighboring cells.
mask = conv2(double(mask),ones(3),'same')>0;
end

function [code,settleTime] = classify(Y,b0,par,D,num,dt)
stepsPerCheck = round(num.checkpoint/dt);
h = num.checkpoint/stepsPerCheck;
code = zeros(size(b0));
settleTime = nan(size(b0));
active = 1:numel(b0);
previous = zeros(size(b0));
consecutive = zeros(size(b0));

% Classify using state errors and ODE residuals at successive checkpoints.
% Disease-free classification also requires the analytical stability conditions
% and negative instantaneous infection growth.
for t = num.checkpoint:num.checkpoint:num.maxTime
    rewards = b0(active);
    for k = 1:stepsPerCheck
        Y = rk4_step(Y,rewards,par,h);
    end
    [xR,nR] = protection(Y(6,:));
    [xF,nF] = protection(Y(7,:));
    I = exp(Y(5,:));
    M = Y(8,:);
    infected = Y(1:4,:).*I;
    [~,dPhysical,growth] = rhs(Y,rewards,par);
    residual = max(abs(dPhysical),[],1);
    endemicError = max([abs(infected-D.endemicState(1:4)); nR; xF; ...
        abs(M-D.endemicPrevalence)],[],1);
    diseaseFreeError = max([abs(infected); I; xR; nF; abs(M)],[],1);
    finite = all(isfinite(Y),1) & isfinite(residual) & ...
        all(Y(1:4,:)>=-1e-10,1) & all(Y(1:4,:)<=1+1e-10,1);
    current = zeros(size(rewards));
    current(finite & endemicError<num.stateTol & residual<num.residualTol) = 1;
    canMaintainProtection = rewards>D.b0Critical;
    current(finite & diseaseFreeError<num.stateTol & residual<num.residualTol & ...
        canMaintainProtection & D.invasionRatio<1 & growth<0) = 2;
    consecutive(current~=previous | current==0) = 0;
    consecutive(current>0) = consecutive(current>0)+1;
    done = consecutive>=num.nChecks;
    code(active(done)) = current(done);
    settleTime(active(done)) = t;
    % Retire completed or invalid trajectories.
    retire = done | ~finite;
    if all(retire)
        break
    end
    active = active(~retire);
    Y = Y(:,~retire);
    previous = current(~retire);
    consecutive = consecutive(~retire);
end
end

%% Plotting

function fig = draw_figure(D)
fig = figure('Color','w','Units','centimeters','Position',[2 2 22.1 9.0], ...
    'Name','Risk-independent conformity reward','NumberTitle','off');

% Match PDF page size to the figure.
fig.PaperUnits = 'centimeters';
pageSize = fig.Position(3:4);
fig.PaperSize = pageSize;
fig.PaperPosition = [0 0 pageSize];
fig.PaperPositionMode = 'manual';

axA = axes(fig,'Position',[.086 .174 .386 .715]);
axB = axes(fig,'Position',[.581 .174 .386 .715]);
set([axA axB],'Box','on','TickDir','in','TickLength',[.017 .017], ...
    'FontName','Times New Roman','FontSize',10,'TickLabelInterpreter','latex', ...
    'LineWidth',.8,'Layer','top','SortMethod','childorder');
hold(axA,'on');
hold(axB,'on');

% Plot discrete outcome cells without interpolation.
bEdges = [D.b0(1), (D.b0(1:end-1)+D.b0(2:end))/2, D.b0(end)];
xEdges = [D.xF0(1), (D.xF0(1:end-1)+D.xF0(2:end))/2, D.xF0(end)];
[X,Y] = meshgrid(bEdges,xEdges);
Z = D.outcome([1:end end],[1:end end])+1;
surface(axA,X,Y,zeros(size(X)),Z,'FaceColor','flat','EdgeColor','none', ...
    'CDataMapping','direct');
colormap(axA,[210 210 210; 245 228 220; 216 233 225]/255);
view(axA,2);
xline(axA,D.b0Critical,'--','Color',[.39 .39 .39],'LineWidth',1);
text(axA,D.b0Critical-.017,.43,{'Disease-free','stability threshold'}, ...
    'HorizontalAlignment','right','Interpreter','latex','FontSize',9.4, ...
    'Color',[.31 .31 .31]);
text(axA,.149,.625,'Endemic infection','HorizontalAlignment','center', ...
    'Interpreter','latex','FontSize',10.2,'Color',[116 51 31]/255);
text(axA,.575,.925,{'Disease','elimination'},'HorizontalAlignment','center', ...
    'VerticalAlignment','middle','Interpreter','latex','FontSize',9.5, ...
    'Color',[22 83 68]/255);
if any(D.outcome(:)==0)
    text(axA,.02,.07,'Gray: unresolved','HorizontalAlignment','left', ...
        'Interpreter','latex','FontSize',8,'Color',[.22 .22 .22], ...
        'BackgroundColor','w','Margin',2);
end

colors = [37 37 37; 18 102 83; 155 63 39]/255;
symbols = {'o','^','s'};
styles = {'-','-','--'};
labels = {'$(0,\,0.98)$','$(0.40,\,0.98)$','$(0.40,\,0.10)$'};
% Stagger markers on overlapping trajectories.
markerTimes = {[50 65 80 105], [10 30 70 95 110], [5 15 35 55 90 115]};
handles = gobjects(1,size(D.examples,1));
for k = 1:size(D.examples,1)
    color = colors(k,:);
    plot(axA,D.examples(k,1),D.examples(k,2),'LineStyle','none','Marker',symbols{k}, ...
        'MarkerFaceColor',color,'MarkerEdgeColor','w','MarkerSize',5.5,'Clipping','off');
    markerIdx = arrayfun(@(t) find(abs(D.time-t)==min(abs(D.time-t)),1),markerTimes{k});
    handles(k) = plot(axB,D.time,D.prevalence(:,k), ...
        'Color',color,'LineStyle',styles{k},'LineWidth',1.5, ...
        'Marker',symbols{k},'MarkerIndices',unique(markerIdx), ...
        'MarkerFaceColor',color,'MarkerEdgeColor','w','MarkerSize',5.5);
end
set(axA,'XLim',[D.b0(1) D.b0(end)],'YLim',[D.xF0(1) D.xF0(end)], ...
    'XTick',0:.1:.6,'YTick',.2:.2:.8);
set(axB,'XLim',[0 120],'YLim',[-.014 .65],'XTick',0:20:120,'YTick',0:.1:.6, ...
    'XGrid','off','YGrid','off');
xlabel(axA,'$B_0$','Interpreter','latex','FontSize',12);
ylabel(axA,'$x_F(0)$','Interpreter','latex','FontSize',12);
xlabel(axB,'Time','Interpreter','latex','FontSize',12);
ylabel(axB,'$I$','Interpreter','latex','FontSize',12);
title(axA,'$(a)\quad$ Long-term outcomes','Interpreter','latex','FontSize',12,'FontWeight','normal');
title(axB,'$(b)\quad$ Infection trajectories','Interpreter','latex','FontSize',12,'FontWeight','normal');

lg = legend(axB,handles,labels,'Interpreter','latex','Box','off','FontSize',9, ...
    'AutoUpdate','off');
lg.Title.String = '$(B_0,\,x_F(0))$';
lg.Title.Interpreter = 'latex';
lg.Units = 'normalized';
drawnow;
position = lg.Position;
position(1) = axB.Position(1)+.961*axB.Position(3)-position(3);
position(2) = axB.Position(2)+.5*(axB.Position(4)-position(4));
lg.Position = position;
end

%% Data export

function write_figure_data(fig,D)
rootDir = fileparts(mfilename('fullpath'));
sourceDir = fullfile(rootDir,'source_data');
figureDir = fullfile(rootDir,'generated_figures','B0');
if ~isfolder(sourceDir), mkdir(sourceDir); end
if ~isfolder(figureDir), mkdir(figureDir); end

[B0,xF0] = meshgrid(D.b0,D.xF0);
outcomes = table(B0(:),xF0(:),D.outcome(:),D.settleTime(:), ...
    D.validation.fineTestMask(:), ...
    'VariableNames',{'B0','xF0','outcome_code','settle_time','fine_step_checked'});
writetable(outcomes,fullfile(sourceDir,'Fig8_outcome_grid.csv'));

nSamples = numel(D.time);
nExamples = size(D.examples,1);
example = repelem((1:nExamples)',nSamples);
trajectories = table(example,repelem(D.examples(:,1),nSamples), ...
    repelem(D.examples(:,2),nSamples),repmat(D.time(:),nExamples,1), ...
    D.prevalence(:),D.xR(:),D.xF(:),D.M(:),D.Phi(:), ...
    'VariableNames',{'example','B0','xF0','time','I','xR','xF','M','Phi'});
writetable(trajectories,fullfile(sourceDir,'Fig8_trajectories.csv'));
save(fullfile(sourceDir,'Fig8_data.mat'),'D');

stem = fullfile(figureDir,'B0_effects');
savefig(fig,[stem '.fig']);
print(fig,[stem '.pdf'],'-dpdf','-vector');
exportgraphics(fig,[stem '.png'],'Resolution',300);
end

%% Model and numerical integration

function Y = rk4_step(Y,b0,par,h)
k1 = rhs(Y,b0,par);
k2 = rhs(Y+h/2*k1,b0,par);
k3 = rhs(Y+h/2*k2,b0,par);
k4 = rhs(Y+h*k3,b0,par);
Y = Y+h/6*(k1+2*k2+2*k3+k4);
% Normalize infection shares after each RK4 step.
Y(1:4,:) = Y(1:4,:)./sum(Y(1:4,:),1);
end

function [x,n] = protection(logit)
% Evaluate the logistic function and its complement without cancellation.
e = exp(-abs(logit));
small = e./(1+e);
large = 1./(1+e);
x = small;
n = large;
positive = logit>=0;
x(positive) = large(positive);
n(positive) = small(positive);
end

function [dY,dPhysical,growth] = rhs(Y,b0,par)
% Transformed states: infection shares, log(I), logit(xR), logit(xF), M.
W = Y(1:4,:);
I = exp(Y(5,:));
[xR,nR] = protection(Y(6,:));
[xF,nF] = protection(Y(7,:));
M = Y(8,:);
p = par.p;
Phi = p*xR+(1-p)*xF;
exposurePerInfection = par.beta*(W(1,:)+W(3,:)+par.sigma_i*(W(2,:)+W(4,:)));
riskBenefit = par.CI*(1-par.sigma_s)*M.*(1-(1-par.sigma_i)*Phi);
matchingReward = b0+par.BC*M;

uR = par.kR*xR.*(par.CN+riskBenefit);
vR = par.kR*nR*par.CA;
uF = par.kF*xF.*(par.CN+matchingReward.*Phi);
vF = par.kF*nF.*(par.CA+matchingReward.*(1-Phi));
flowR = uR.*W(1,:)-vR.*W(2,:);
flowF = uF.*W(3,:)-vF.*W(4,:);
mass = [p*nR; p*xR; (1-p)*nF; (1-p)*xF];
susceptibility = [1; par.sigma_s; 1; par.sigma_s];
dInfectionPerI = susceptibility.*exposurePerInfection.*(mass-I.*W) ...
    -par.gamma*W+[-flowR; flowR; -flowF; flowF];
growth = sum(dInfectionPerI,1);
deltaR = par.CN-par.CA+riskBenefit;
deltaF = par.CN-par.CA+matchingReward.*(2*Phi-1);
dM = par.alpha*(I-M);
dY = [dInfectionPerI-W.*growth; growth; par.kR*deltaR; par.kF*deltaF; dM];
if nargout>1
    % Derivatives in the original seven-dimensional system.
    dPhysical = [I.*dInfectionPerI; par.kR*xR.*nR.*deltaR; ...
        par.kF*xF.*nF.*deltaF; dM];
end
end