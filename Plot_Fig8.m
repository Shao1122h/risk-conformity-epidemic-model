function [fig,D] = Plot_Fig8(writeOutput)
%PLOT_FIG8 Risk-independent conformity and infection outcomes (Case I).
%   [fig,D] = Plot_Fig8() computes the outcome map and example trajectories.
%   Plot_Fig8(true) also writes the figure and source data to the package.
%   D.outcome: 1 = endemic equilibrium, 2 = disease-free equilibrium,
%              0 = unresolved (not classified as either target equilibrium).
%   D.validation records the time-step sensitivity checks. Grid points near
%   outcome boundaries are reintegrated with a smaller RK4 time step.

arguments
    writeOutput (1,1) logical = false
end

par = struct('beta',0.90,'p',0.20,'alpha',0.70,'gamma',0.30, ...
    'sigma_s',0.30,'sigma_i',0.25,'kR',2,'kF',0.4, ...
    'CI',7,'CA',1.4,'CN',1.2,'BC',4.5,'xR0',0.05,'I0',0.01,'M0',0.01);
num = struct('dt',0.2,'fineDt',0.1,'refineDt',0.05, ...
    'checkpoint',25,'maxTime',60000,'stateTol',1e-6, ...
    'residualTol',1e-6,'nChecks',4,'plotDt',0.05);
D.par = par;
D.numerics = num;
D.b0 = linspace(0,0.65,66);
D.xF0 = linspace(0.05,0.995,96);
D.examples = [0,0.98; 0.40,0.98; 0.40,0.10];

% Analytical conditions for the disease-free corner (x_R,x_F)=(0,1).
assert(par.CA>par.CN && par.p<0.5, ...
    'The analytical threshold used here requires D<0 and p<1/2.');
D.b0Critical = (par.CA-par.CN)/(1-2*par.p);
D.invasionRatio = (par.beta/par.gamma)* ...
    (par.p+(1-par.p)*par.sigma_s*par.sigma_i);
assert(D.invasionRatio<1,'The plotted threshold requires R_0^{01}<1.');
[D.endemicPrevalence,D.endemicState] = endemic_at_corner(par);
D.diseaseFreeState = [zeros(4,1);0;1;0];

[B0,XF] = meshgrid(D.b0,D.xF0);
b0 = B0(:).';
xF0 = XF(:).';
initial = initial_states(xF0,par);
fprintf('Computing %d grid points (dt = %.3g)...\n',numel(b0),num.dt);
[coarse,settleTime] = classify(initial,b0,par,D,num,num.dt);
coarseMap = reshape(coarse,size(B0));
D.validation.coarseOutcome = coarseMap;
D.validation.coarseSettleTime = reshape(settleTime,size(B0));

% Check both sides of every sampled outcome interface, plus unclassified
% cells and their immediate neighbors. This is a targeted, not exhaustive,
% time-step sensitivity test.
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
        % Accept a changed classification only when the two finer steps
        % agree. Otherwise leave the cell explicitly unresolved.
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

% Independently classify the three example trajectories at both finer steps.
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

% Time series for display. No clipping or extinction event is applied.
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
fig = draw_figure(D);
if writeOutput
    write_figure_data(fig,D);
end
end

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

function [Istar,eq] = endemic_at_corner(par)
% At (x_R,x_F)=(1,0) the bidirectional switching flows vanish.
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
% Initial infections are distributed proportionally to subgroup sizes.
% The first four variables are shares of total infection, not prevalences.
Y = [par.p*(1-xR0); par.p*xR0; (1-par.p)*(1-xF0); (1-par.p)*xF0; ...
    repmat(log(par.I0),1,n); log(xR0./(1-xR0)); log(xF0./(1-xF0)); ...
    repmat(par.M0,1,n)];
end

function mask = interface_mask(A)
% Mark adjacent cells with different classifications (4-neighbor stencil).
mask = A==0;
h = A(:,1:end-1)~=A(:,2:end);
v = A(1:end-1,:)~=A(2:end,:);
mask(:,1:end-1) = mask(:,1:end-1) | h;
mask(:,2:end) = mask(:,2:end) | h;
mask(1:end-1,:) = mask(1:end-1,:) | v;
mask(2:end,:) = mask(2:end,:) | v;
% Include one extra cell around the marked interface.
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

% Require convergence of all seven physical state variables and a small
% seven-dimensional ODE residual at several successive checkpoints.
% Retain log(I) so small but nonzero infections may rebound. Do not classify
% a low-infection transient as disease-free unless the target is stable.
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
    % Both state errors include each of the four infection compartments.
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
    % A nonfinite trajectory is unresolved, not an endemic/DFE outcome.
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

function Y = rk4_step(Y,b0,par,h)
k1 = rhs(Y,b0,par);
k2 = rhs(Y+h/2*k1,b0,par);
k3 = rhs(Y+h/2*k2,b0,par);
k4 = rhs(Y+h*k3,b0,par);
Y = Y+h/6*(k1+2*k2+2*k3+k4);
% Preserve the unit sum of the infectious composition through roundoff.
% Do not clip log(I) or either behavioral logit to finite bounds.
Y(1:4,:) = Y(1:4,:)./sum(Y(1:4,:),1);
end

function [dY,dPhysical,growth] = rhs(Y,b0,par)
% Transformed variables: infection shares, log(I), logit(xR), logit(xF), M.
% Each column is an independent trajectory; only Case I is used.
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
    % Chain rule: derivatives in the original seven-dimensional system.
    dPhysical = [I.*dInfectionPerI; par.kR*xR.*nR.*deltaR; ...
        par.kF*xF.*nF.*deltaF; dM];
end
end

function [x,n] = protection(logit)
% Evaluate logistic and its complement without subtractive cancellation.
e = exp(-abs(logit));
small = e./(1+e);
large = 1./(1+e);
x = small;
n = large;
positive = logit>=0;
x(positive) = large(positive);
n(positive) = small(positive);
end

function fig = draw_figure(D)
fig = figure('Color','w','Units','centimeters','Position',[2 2 22.1 9.0], ...
    'Name','Risk-independent conformity reward','NumberTitle','off');

% Match the PDF page to the figure canvas when using File > Save As.
fig.PaperUnits = 'centimeters';
pageSize = fig.Position(3:4);
fig.PaperSize = pageSize;
fig.PaperPosition = [0 0 pageSize];
fig.PaperPositionMode = 'manual';

axA = axes(fig,'Position',[.086 .174 .386 .715]);
% Leave room for the rightmost x-axis tick label.
axB = axes(fig,'Position',[.581 .174 .386 .715]);
set([axA axB],'Box','on','TickDir','in','TickLength',[.017 .017], ...
    'FontName','Times New Roman','FontSize',10,'TickLabelInterpreter','latex', ...
    'LineWidth',.8,'Layer','top','SortMethod','childorder');
hold(axA,'on');
hold(axB,'on');

% Draw sampled cells, with no interpolation between discrete outcomes.
% Restrict the visible y range to the sampled interior initial fractions.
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
% Stagger the markers so that curves with nearly identical prevalence
% (during the initial transient or at the endemic equilibrium) remain distinct.
markerTimes = {[50 65 80 105], [10 30 70 95 110], [5 15 35 55 90 115]};
handles = gobjects(1,size(D.examples,1));
for k = 1:size(D.examples,1)
    color = colors(k,:);
    plot(axA,D.examples(k,1),D.examples(k,2),'LineStyle','none','Marker',symbols{k}, ...
        'MarkerFaceColor',color,'MarkerEdgeColor','w','MarkerSize',5.5,'Clipping','off');
    markerIdx = arrayfun(@(t) find(abs(D.time-t)==min(abs(D.time-t)),1),markerTimes{k});
    % The legend uses the actual trajectory handle, not a dummy line.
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
