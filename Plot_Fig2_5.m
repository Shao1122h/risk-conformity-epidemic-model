function Plot_Fig2_5
% Figures 2-5: equilibrium branches, bifurcation events, and stable
% periodic-orbit envelopes as functions of the transmission rate beta,
% for four combinations of class composition p and risk-updating rate alpha.
%
% Workflow (see README):
%   1. Plot_Fig2_5                          -> equilibrium_data.mat
%   2. Calculate_Periodic_Orbits_Fig2_5     -> alpha_p_matcont_envelopes.mat
%   3. Plot_Fig2_5                          -> figures with cycle envelopes

%% 1. Parameters (Table 1)
par.beta_baseline = 1.4;
par.gamma = 0.3;
par.sigma_s = 0.3;
par.sigma_i = 0.25;
par.kR = 2;
par.kF = 0.4;
par.CI = 7;
par.CA = 1.4;
par.CN = 1.2;
par.BC = 4.5;
par.D = par.CN-par.CA;              % protection incentive D

betaMin = 0;
betaMax = 2;
nPoints = 1601;                      % base number of points per branch

% Each row of scenarios is [p, alpha]. panelOrder maps the displayed
% panels (a)-(d) to rows of scenarios. In this file, "panel" always
% refers to the row index of scenarios, not to the displayed letter.
scenarios = [.2 .5; .6 .5; .2 .7; .6 .7];
panelOrder = [4 3 2 1];

% 'publication': cycle envelopes only in the infection figure (Fig 4)
% 'stable'     : cycle envelopes in all four figures
% 'none'       : no cycle envelopes
envelopeMode = 'publication';

% Folders are defined relative to this file.
rootDir = fileparts(mfilename('fullpath'));
sourceDir = fullfile(rootDir,'source_data');
figureDir = fullfile(rootDir,'generated_figures','alpha_p');
if ~exist(sourceDir,'dir'), mkdir(sourceDir); end
if ~exist(figureDir,'dir'), mkdir(figureDir); end

%% 2. Equilibrium branches and bifurcation events
results = struct('D',par.D,'scenarios',scenarios,'datasets',{{}});
for panel = 1:4
    par.alpha = scenarios(panel,2);
    p = model_parameters(par,scenarios(panel,1),betaMin,betaMax);
    E = detect_events(p);                 % events are used to refine the branches
    C = equilibrium_curves(p,nPoints,E);
    results.datasets{panel} = struct('parameters',p,'curves',C,'events',E);
    write_event_table(E,fullfile(sourceDir, ...
        sprintf('alpha_p_events_panel_%d.csv',panel)));
    fprintf('Panel %d: p=%.1f, alpha=%.1f, %d events\n', ...
        panel,p.p,p.alpha,numel(E));
end
% Hopf points stored here are the starting points for MatCont continuation.
save(fullfile(figureDir,'equilibrium_data.mat'),'results','-v7.3');

%% 3. Periodic-orbit envelopes
envelopeFile = fullfile(sourceDir,'alpha_p_matcont_envelopes.mat');
if isfile(envelopeFile)
    load(envelopeFile,'envelopeResults');
else
    % First run: periodic orbits have not been computed yet.
    envelopeResults = struct('cycles',[]);
    envelopeMode = 'none';
end

%% 4. Figures 2-5 (x_R, x_F, I, Phi)
coords = {'R','F','I','Phi'};
equilibriumLabels = {'$x_R^*$','$x_F^*$','$I^*$','$\Phi^*$'};
mixedLabels = {'$x_R$','$x_F$','$I$','$\Phi$'};   % used when cycles are shown
for k = 1:4
    showCycles = show_cycles(envelopeMode,coords{k});
    fig = figure('Color','w','Units','centimeters','Position',[2 2 22 19], ...
        'Name',coords{k});
    axesMain = gobjects(4,1);
    for displayPanel = 1:4
        panel = panelOrder(displayPanel);
        d = results.datasets{panel};
        row = floor((displayPanel-1)/2);
        col = mod(displayPanel-1,2);
        ax = axes('Parent',fig,'Position',[.085+.49*col .58-.435*row .39 .335]);
        axesMain(displayPanel) = ax;
        hold(ax,'on');
        xlim(ax,[0 2]); ylim(ax,[-.015 1.025]);

        draw_projection(ax,d,coords{k});
        if showCycles
            draw_envelopes(ax,envelopeResults,panel,coords{k});
            yLabel = mixedLabels{k};
        else
            yLabel = equilibriumLabels{k};
        end

        xticks(ax,0:.4:2); yticks(ax,0:.2:1);
        xlabel(ax,'$\beta$','Interpreter','latex');
        ylabel(ax,yLabel,'Interpreter','latex');
        panelTitle = sprintf('$(%c)\\; p=%.1f,\\; \\alpha=%.1f$', ...
            'a'+displayPanel-1,scenarios(panel,1),scenarios(panel,2));
        title(ax,panelTitle,'Interpreter','latex','FontWeight','normal','FontSize',11);
        set(ax,'FontName','Times New Roman','FontSize',10,'TickLabelInterpreter','latex', ...
            'Box','on','LineWidth',.9,'Layer','top','TickDir','in');
        grid(ax,'on'); ax.GridAlpha = .12;

        % Reference lines: invasion threshold beta = gamma and baseline beta
        betaDFE = d.parameters.gamma;
        betaBase = d.parameters.beta_baseline;
        refLineColor = [.32 .32 .32];
        refTextColor = [.08 .08 .08];
        xline(ax,betaDFE,':','Color',refLineColor,'LineWidth',1.05,'HandleVisibility','off');
        xline(ax,betaBase,':','Color',refLineColor,'LineWidth',1.05,'HandleVisibility','off');
        if displayPanel==1
            text(ax,betaDFE-.025,.14, ...
                ['$\beta_c^{(0,0)}=',num2str(betaDFE,'%.1f'),'$'], ...
                'Interpreter','latex','Rotation',90,'FontSize',8.2, ...
                'Color',refTextColor,'HorizontalAlignment','center', ...
                'VerticalAlignment','middle','Clipping','on');
            betaBaseLabelY = .14;
            if strcmp(coords{k},'I'), betaBaseLabelY = .28; end
            text(ax,betaBase-.025,betaBaseLabelY, ...
                ['$\beta=',num2str(betaBase,'%.1f'),'$'], ...
                'Interpreter','latex','Rotation',90,'FontSize',8.2, ...
                'Color',refTextColor,'HorizontalAlignment','center', ...
                'VerticalAlignment','middle','Clipping','on');
        end
        add_event_insets(fig,ax,d,coords{k},envelopeResults,panel,showCycles);
    end

    % Legend built from invisible dummy objects
    ax = axesMain(1);
    h = gobjects(1,6);
    h(1) = plot(ax,nan,nan,'k-','LineWidth',1.5);
    h(2) = plot(ax,nan,nan,'--','Color',[.78 .12 .12],'LineWidth',1.5);
    h(3) = plot(ax,nan,nan,'ko','MarkerFaceColor','k');
    h(4) = plot(ax,nan,nan,'ko','MarkerFaceColor','w');
    h(5) = plot(ax,nan,nan,'kd','MarkerFaceColor','k');
    h(6) = plot(ax,nan,nan,'ks','MarkerFaceColor','w');
    legendText = {'Stable equilibrium','Unstable equilibrium', ...
        'Stability-changing Hopf','Hopf on unstable branch', ...
        'Saddle-node','Boundary contact'};
    if showCycles
        h(end+1) = plot(ax,nan,nan,'-','Color',[.00 .38 .68],'LineWidth',1.5);
        legendText{end+1} = 'Stable cycle envelope';
    end
    lg = legend(ax,h,legendText,'NumColumns',min(4,numel(h)), ...
        'Box','off','FontSize',7.5);
    lg.Units = 'normalized';
    lg.Position = [.15 .004 .72 .052];

    drawnow;
    stem = fullfile(figureDir,['beta_' coords{k} '_2x2_with_matcont_envelope']);
    savefig(fig,[stem '.fig']);
    exportgraphics(fig,[stem '.png'],'Resolution',300);
    exportgraphics(fig,[stem '.pdf'],'ContentType','vector');
end

fprintf('Figures 2-5 saved in %s\n',figureDir);
end

%% ========================================================================
%  Model and equilibria
%  ========================================================================

function p = model_parameters(par,pFraction,betaMin,betaMax)
% Scenario parameters and the aggregate values at interior equilibria.
p = par;
p.p = pFraction;
p.beta_min = betaMin;
p.beta_max = betaMax;
p.K = p.CI*(1-p.sigma_s);                          % risk coefficient in Delta_R
p.Phi0 = (p.BC+p.K)/(2*p.BC+p.K*(1-p.sigma_i));    % Phi* (Eq. 20)
p.I0 = -p.D/(p.BC*(2*p.Phi0-1));                   % I*   (Eq. 20)
% Range of x_R on the interior branch, from x_F = (Phi0 - p*x_R)/(1-p) in [0,1]
p.rlo = max(0,(p.Phi0-(1-p.p))/p.p);
p.rhi = min(1,p.Phi0/p.p);
end

function C = equilibrium_curves(p,nPoints,E)
% Corner branches (x_R, x_F in {0,1}) are computed for prescribed beta.
% Branches with at least one interior behavioral fraction are parameterized
% by that fraction; beta is recovered along the branch.
C = repmat(empty_curve(),0,1);

for r = 0:1
    for f = 0:1
        th = corner_threshold(r,f,p);
        bs = unique([linspace(p.beta_min,p.beta_max,nPoints), ...
            th,th+1e-7,p.beta_baseline,[E.beta]]);
        bs = bs(bs>=p.beta_min & bs<=p.beta_max);

        % Disease-free equilibrium with behavior (r,f)
        c = empty_curve();
        for b = bs
            c = add_point(c,b,[zeros(4,1);r;f;0],p);
        end
        C(end+1) = c;

        % Endemic equilibrium with behavior (r,f), above the corner threshold
        c = empty_curve();
        for b = bs(bs>th)
            c = add_point(c,b,corner_equilibrium(r,f,b,p),p);
        end
        C(end+1) = c;
    end
end

% Branch types: R0/R1 fix x_R at 0/1, F0/F1 fix x_F at 0/1, INT is interior.
for item = {'R0','R1','F0','F1','INT'}
    kind = item{1};
    if strcmp(kind,'INT')
        lo = p.rlo; hi = p.rhi;
    else
        lo = 0; hi = 1;
    end
    xx = linspace(lo,hi,nPoints);
    if strcmp(kind,'R1')
        xx = [xx,linspace(0,.10,nPoints)];      % extra resolution near x_F = 0
    end
    % Refine around events located on this branch
    sameKind = strcmp({E.kind},kind);
    if any(sameKind)
        anchors = sort([E(sameKind).x]);
        width = max((hi-lo)/nPoints,1e-6);
        xx = [xx,anchors];
        for j = 1:numel(anchors)
            xx = [xx,linspace(anchors(j)-width,anchors(j)+width,41)];
        end
        for j = 1:numel(anchors)-1
            if anchors(j+1)-anchors(j) < .02*(hi-lo)
                xx = [xx,linspace(anchors(j),anchors(j+1),81)];
            end
        end
    end
    xx = unique(xx(xx>=lo & xx<=hi));

    c = empty_curve();
    for x = xx
        [b,y] = behavior_branch(kind,x,p);
        if isfinite(b), c = add_point(c,b,y,p); end
    end
    C(end+1) = c;
end
end

function c = empty_curve()
c = struct('beta',[],'y',zeros(7,0),'full_spec',[]);
end

function c = add_point(c,b,y,p)
% Store an equilibrium and the largest real part of its eigenvalues.
c.beta(end+1) = b;
c.y(:,end+1) = y;
c.full_spec(end+1) = max(real(spectrum(y,b,p)));
end

function [b,y] = behavior_branch(kind,x,p)
% Equilibrium on a behavioral branch with parameter x.
% Returns b = NaN where the branch is not biologically feasible.
switch kind
    case 'R0',  r = 0; f = x;
    case 'R1',  r = 1; f = x;
    case 'F0',  r = x; f = 0;
    case 'F1',  r = x; f = 1;
    case 'INT', r = x; f = (p.Phi0-p.p*x)/(1-p.p);
end
Phi = p.p*r+(1-p.p)*f;

% Infection prevalence from the payoff-balance condition(s)
if strcmp(kind,'INT')
    I = p.I0;                                   % Delta_R = Delta_F = 0
elseif kind(1)=='R'                             % x_F interior: Delta_F = 0
    if 2*Phi-1 <= 0, b = nan; y = []; return; end
    I = -p.D/(p.BC*(2*Phi-1));
else                                            % x_R interior: Delta_R = 0
    I = -p.D/(p.K*(1-(1-p.sigma_i)*Phi));
end
[b,y] = prescribed_behavior_equilibrium(r,f,I,p);
end

function [b,y] = prescribed_behavior_equilibrium(r,f,I,p)
% Given x_R, x_F, and I (with M = I), solve for q = beta*Lambda such that
% the infected compartments sum to I, then recover beta = q/Lambda.
b = nan; y = [];
if I<=0 || I>=1, return; end
fun = @(q) sum(infected_given_q(q,I,r,f,p))-I;
hi = 1;
while fun(hi) < 0, hi = 2*hi; end              % total infection -> 1 as q -> inf
q = fzero(fun,[0 hi],optimset('TolX',1e-12,'Display','off'));
ii = infected_given_q(q,I,r,f,p);
b = q/(ii(1)+ii(3)+p.sigma_i*(ii(2)+ii(4)));
y = [ii;r;f;I];
end

function infected = infected_given_q(q,I,r,f,p)
% Infected compartments [I_n^R; I_a^R; I_n^F; I_a^F] for given q,
% from the 2x2 linear balance in each class (S1 Text, Eqs. S1.19-S1.25).
Phi = p.p*r+(1-p.p)*f;
u = [p.kR*r*(p.CN+p.K*I*(1-(1-p.sigma_i)*Phi)), ...
     p.kF*f*(p.CN+p.BC*I*Phi)];
v = [p.kR*(1-r)*p.CA, ...
     p.kF*(1-f)*(p.CA+p.BC*I*(1-Phi))];
mass = [p.p,1-p.p];
xs = [r,f];
infected = zeros(4,1);
for j = 1:2
    a = q+p.gamma+u(j);
    d = p.sigma_s*q+p.gamma+v(j);
    detA = a*d-u(j)*v(j);
    bn = q*mass(j)*(1-xs(j));
    ba = p.sigma_s*q*mass(j)*xs(j);
    infected(2*j-1) = (d*bn+v(j)*ba)/detA;
    infected(2*j)   = (u(j)*bn+a*ba)/detA;
end
end

function th = corner_threshold(r,f,p)
% Invasion threshold of the disease-free equilibrium with behavior (r,f).
Phi = p.p*r+(1-p.p)*f;
th = p.gamma/(1-(1-p.sigma_s*p.sigma_i)*Phi);
end

function y = corner_equilibrium(r,f,b,p)
% Endemic equilibrium with x_R = r and x_F = f (no behavioral switching).
Phi = p.p*r+(1-p.p)*f;
fun = @(q) b*((1-Phi)/(p.gamma+q)+p.sigma_s*p.sigma_i*Phi/(p.gamma+p.sigma_s*q))-1;
q = fzero(fun,[0 max(10,2*b)],optimset('TolX',1e-12,'Display','off'));
ii = [p.p*(1-r)*q/(p.gamma+q); ...
      p.p*r*p.sigma_s*q/(p.gamma+p.sigma_s*q); ...
      (1-p.p)*(1-f)*q/(p.gamma+q); ...
      (1-p.p)*f*p.sigma_s*q/(p.gamma+p.sigma_s*q)];
y = [ii;r;f;sum(ii)];
end

function dy = rhs(y,b,p)
% Seven-dimensional reduced system (Eq. 18).
% y = [I_n^R; I_a^R; I_n^F; I_a^F; x_R; x_F; M]
nr = y(1); ar = y(2); nf = y(3); af = y(4);
r = y(5); f = y(6); M = y(7);
I = sum(y(1:4));
Lambda = nr+nf+p.sigma_i*(ar+af);
Phi = p.p*r+(1-p.p)*f;
H = 1-(1-p.sigma_i)*Phi;
uR = p.kR*r*(p.CN+p.K*M*H);
vR = p.kR*(1-r)*p.CA;
uF = p.kF*f*(p.CN+p.BC*M*Phi);
vF = p.kF*(1-f)*(p.CA+p.BC*M*(1-Phi));
dy = [b*Lambda*(p.p*(1-r)-nr)-p.gamma*nr-uR*nr+vR*ar; ...
      b*p.sigma_s*Lambda*(p.p*r-ar)-p.gamma*ar+uR*nr-vR*ar; ...
      b*Lambda*((1-p.p)*(1-f)-nf)-p.gamma*nf-uF*nf+vF*af; ...
      b*p.sigma_s*Lambda*((1-p.p)*f-af)-p.gamma*af+uF*nf-vF*af; ...
      p.kR*r*(1-r)*(p.D+p.K*M*H); ...
      p.kF*f*(1-f)*(p.D+p.BC*M*(2*Phi-1)); ...
      p.alpha*(I-M)];
end

function ev = spectrum(y,b,p)
% Eigenvalues of the full 7x7 Jacobian (centered finite differences).
J = zeros(7);
for j = 1:7
    h = 1e-6*max(1,abs(y(j)));
    yp = y; ym = y;
    yp(j) = yp(j)+h; ym(j) = ym(j)-h;
    J(:,j) = (rhs(yp,b,p)-rhs(ym,b,p))/(2*h);
end
ev = eig(J);
end

%% ========================================================================
%  Bifurcation events
%  ========================================================================

function E = detect_events(p)
% Event names:
%   CR0, CR1, CF0, CF1 : boundary contacts at the ends of the interior branch
%   SNint, SNR0, ...   : saddle-node points (turning points of beta)
%   H1, H2, ...        : Hopf points on the interior branch
%   BF*_R*, BR*_F*     : ends of boundary branches (contact with a corner)
%   H_R1_1, ...        : Hopf points on boundary branches
E = repmat(empty_event(),1,0);

% Boundary contacts of the interior branch
tol = 2e-8;
for x = [p.rlo,p.rhi]
    [b,y] = behavior_branch('INT',x,p);
    if ~beta_in_range(b,p), continue; end
    if abs(y(5))   <= tol, E(end+1) = make_event('CR0','INT',x,p); end
    if abs(y(5)-1) <= tol, E(end+1) = make_event('CR1','INT',x,p); end
    if abs(y(6))   <= tol, E(end+1) = make_event('CF0','INT',x,p); end
    if abs(y(6)-1) <= tol, E(end+1) = make_event('CF1','INT',x,p); end
end

% Saddle-node points
for item = {'INT','R0','R1','F0','F1'}
    kind = item{1};
    F = find_fold_events(kind,p);
    base = ['SN' kind];
    if strcmp(kind,'INT'), base = 'SNint'; end
    if numel(F)==1
        F(1).name = base;
    else
        for j = 1:numel(F)
            if strcmp(kind,'INT')
                F(j).name = sprintf('%s%d',base,j);
            else
                F(j).name = sprintf('%s_%d',base,j);
            end
        end
    end
    E = [E,F];
end

% Hopf points on the interior branch
H = find_hopf_events('INT',p);
for j = 1:numel(H), H(j).name = sprintf('H%d',j); end
E = [E,H];

% Ends of boundary branches (free coordinate reaches 0 or 1)
for item = {'R0','R1','F0','F1'}
    kind = item{1};
    for x = [0,1]
        b = branch_beta(kind,x,p);
        if ~beta_in_range(b,p), continue; end
        if kind(1)=='R'
            name = sprintf('BF%d_%s',x,kind);     % x_F reaches x
        else
            name = sprintf('BR%d_%s',x,kind);     % x_R reaches x
        end
        E(end+1) = make_event(name,kind,x,p);
    end
end

% Hopf points on boundary branches
for item = {'R0','R1','F0','F1'}
    kind = item{1};
    H = find_hopf_events(kind,p);
    for j = 1:numel(H), H(j).name = sprintf('H_%s_%d',kind,j); end
    E = [E,H];
end
end

function e = empty_event()
e = struct('name','','kind','','x',nan,'beta',nan,'y',nan(7,1), ...
    'full_spec',nan,'omega',nan,'unstable_other',nan, ...
    'stability_changing',false,'crossing_speed_beta',nan);
end

function e = make_event(name,kind,x,p)
% Non-Hopf event at parameter x on branch kind.
[b,y] = behavior_branch(kind,x,p);
e = empty_event();
e.name = name; e.kind = kind; e.x = x;
e.beta = b; e.y = y;
e.full_spec = max(real(spectrum(y,b,p)));
end

function b = branch_beta(kind,x,p)
b = behavior_branch(kind,x,p);
end

function tf = beta_in_range(b,p)
% False for b = NaN.
tf = b>=p.beta_min-1e-9 && b<=p.beta_max+1e-9;
end

function [lo,hi] = feasible_interval(kind,p)
% Parameter interval on which the branch is feasible (NaN if empty).
if strcmp(kind,'INT')
    lo = p.rlo; hi = p.rhi;
    return
end
xx = linspace(0,1,5001);
ok = isfinite(arrayfun(@(x) branch_beta(kind,x,p),xx));
if ~any(ok)
    lo = nan; hi = nan;
    return
end
lo = xx(find(ok,1,'first'))+2e-5;
hi = xx(find(ok,1,'last'))-2e-5;
end

function E = sort_by_beta(E)
[~,order] = sort([E.beta]);
E = E(order);
end

function F = find_fold_events(kind,p)
% Saddle-node points: local extrema of beta along the parameterized branch.
F = repmat(empty_event(),1,0);
[lo,hi] = feasible_interval(kind,p);
if isnan(lo), return; end

xx = linspace(lo,hi,2401);
bb = arrayfun(@(x) branch_beta(kind,x,p),xx);
runs = logical_runs(isfinite(bb));

% Candidates: sign changes of the increments of beta
candidates = [];
for rr = 1:size(runs,1)
    ids = runs(rr,1):runs(rr,2);
    if numel(ids) < 5, continue; end
    bseg = bb(ids);
    for k = 2:numel(ids)-1
        if (bseg(k)-bseg(k-1))*(bseg(k+1)-bseg(k)) < 0
            candidates(end+1) = ids(k); %#ok<AGROW>
        end
    end
end

% Refine each candidate with fminbnd
opts = optimset('TolX',1e-11,'Display','off');
xFound = [];
for idx = candidates
    if bb(idx)<bb(idx-1) && bb(idx)<bb(idx+1)
        obj = @(z) branch_beta(kind,z,p);          % local minimum
    else
        obj = @(z) -branch_beta(kind,z,p);         % local maximum
    end
    x = fminbnd(obj,xx(idx-1),xx(idx+1),opts);
    if ~beta_in_range(branch_beta(kind,x,p),p), continue; end
    endpointTol = 1e-7*max(1,hi-lo);
    if abs(x-lo)<=endpointTol || abs(x-hi)<=endpointTol, continue; end
    if any(abs(x-xFound) < 5e-7), continue; end
    xFound(end+1) = x; %#ok<AGROW>
    F(end+1) = make_event('SN',kind,x,p); %#ok<AGROW>
end
F = sort_by_beta(F);
end

function E = find_hopf_events(kind,p)
% Hopf points: a complex pair crosses the imaginary axis along the branch.
E = repmat(empty_event(),1,0);
[lo,hi] = feasible_interval(kind,p);
if isnan(lo), return; end
if strcmp(kind,'INT')
    lo = lo+1e-5; hi = hi-1e-5;
end

xx = linspace(lo,hi,2401);
omegaMin = 1e-5;           % minimum imaginary part of a complex eigenvalue
matchTol = 0.20;           % eigenvalue matching between neighboring points
realPairTol = 2e-6;        % |Re| of the critical pair at the Hopf point
omegaPairTol = 2e-5;       % tolerance on |Im| when identifying the pair
degeneracyTol = 2e-6;      % other eigenvalues must stay off the imaginary axis
duplicateBetaTol = 2e-7;
opts = optimset('TolX',1e-12,'Display','off');

for j = 1:numel(xx)-1
    x1 = xx(j); x2 = xx(j+1);
    ev1 = branch_spectrum(kind,x1,p);
    ev2 = branch_spectrum(kind,x2,p);
    if isempty(ev1) || isempty(ev2), continue; end    % infeasible point
    c1 = upper_complex(ev1,omegaMin);
    c2 = upper_complex(ev2,omegaMin);
    if isempty(c1) || isempty(c2), continue; end

    for k = 1:numel(c1)
        % Match eigenvalue c1(k) with its continuation at x2
        [distance,m] = min(abs(c2-c1(k)));
        if distance > matchTol, continue; end
        if real(c1(k))*real(c2(m)) > 0, continue; end % no axis crossing

        % Locate the crossing
        lambdaRef = (c1(k)+c2(m))/2;
        f1 = tracked_real(kind,x1,p,lambdaRef,omegaMin);
        f2 = tracked_real(kind,x2,p,lambdaRef,omegaMin);
        if f1*f2 > 0, continue; end
        xH = fzero(@(z) tracked_real(kind,z,p,lambdaRef,omegaMin),[x1 x2],opts);
        [b,y] = behavior_branch(kind,xH,p);
        if ~beta_in_range(b,p), continue; end

        % Nondegeneracy: exactly one pair on the imaginary axis
        ev = spectrum(y,b,p);
        upper = upper_complex(ev,omegaMin);
        [~,iCrit] = min(abs(upper-lambdaRef));
        lamH = upper(iCrit);
        omegaH = imag(lamH);
        if abs(real(lamH)) > realPairTol, continue; end
        pair = abs(real(ev))<realPairTol & abs(abs(imag(ev))-omegaH)<omegaPairTol;
        if nnz(pair) ~= 2, continue; end
        other = ev(~pair);
        if any(abs(real(other)) < degeneracyTol), continue; end

        % Transversality: nonzero crossing speed with respect to beta
        rho = hopf_crossing_speed(kind,xH,p,lamH,lo,hi,omegaMin);
        if abs(rho) < 1e-5, continue; end

        e = empty_event();
        e.name = 'H'; e.kind = kind; e.x = xH;
        e.beta = b; e.y = y;
        e.full_spec = max(real(ev));
        e.omega = omegaH;
        e.unstable_other = sum(real(other) > degeneracyTol);
        e.stability_changing = (e.unstable_other==0);
        e.crossing_speed_beta = rho;
        if all(abs([E.beta]-b) > duplicateBetaTol)
            E(end+1) = e; %#ok<AGROW>
        end
    end
end
E = sort_by_beta(E);
end

function ev = branch_spectrum(kind,x,p)
% Eigenvalues at parameter x on a branch (empty if infeasible).
[b,y] = behavior_branch(kind,x,p);
if isnan(b)
    ev = [];
else
    ev = spectrum(y,b,p);
end
end

function c = upper_complex(ev,omegaMin)
% Eigenvalues in the upper half-plane, sorted by imaginary part.
c = ev(imag(ev) > omegaMin);
[~,order] = sort(imag(c));
c = c(order);
end

function v = tracked_real(kind,x,p,lambdaRef,omegaMin)
% Real part of the eigenvalue closest to lambdaRef at parameter x.
c = upper_complex(branch_spectrum(kind,x,p),omegaMin);
[~,idx] = min(abs(c-lambdaRef));
v = real(c(idx));
end

function rho = hopf_crossing_speed(kind,xH,p,lambdaH,lo,hi,omegaMin)
% d Re(lambda) / d beta at the Hopf point, by centered differences in x.
h = min(2e-5,max(2e-7,1e-4*(hi-lo)));
xm = max(lo,xH-h);
xp = min(hi,xH+h);
rho = (tracked_real(kind,xp,p,lambdaH,omegaMin)-tracked_real(kind,xm,p,lambdaH,omegaMin)) ...
    /(branch_beta(kind,xp,p)-branch_beta(kind,xm,p));
end

function runs = logical_runs(mask)
% Start and end indices of consecutive true entries.
edges = diff([false,mask(:).',false]);
runs = [find(edges==1).',(find(edges==-1)-1).'];
end

function write_event_table(E,filename)
E = sort_by_beta(E);
T = table({E.name}',{E.kind}',[E.beta]', ...
    arrayfun(@(e) e.y(5),E)',arrayfun(@(e) e.y(6),E)', ...
    arrayfun(@(e) sum(e.y(1:4)),E)',[E.full_spec]',[E.omega]', ...
    [E.unstable_other]',[E.stability_changing]',[E.crossing_speed_beta]', ...
    'VariableNames',{'event','branch','beta','xR','xF','I','full_spec', ...
    'omega','unstable_other','stability_changing','crossing_speed_beta'});
writetable(T,filename);
end

%% ========================================================================
%  Plotting
%  ========================================================================

function v = observable(y,coord,p)
switch coord
    case 'R',   v = y(5,:);
    case 'F',   v = y(6,:);
    case 'I',   v = sum(y(1:4,:),1);
    case 'Phi', v = p.p*y(5,:)+(1-p.p)*y(6,:);
end
end

function draw_projection(ax,d,coord)
% Stable equilibria: black solid lines; unstable: red dashed lines.
% Branches that are constant in beta (e.g., I = 0 or the interior I*) are
% merged before drawing, so that overlapping copies appear as one line.
stableColor = [0 0 0];
unstableColor = [.78 .12 .12];
lineWidth = 1.45;
constantTol = 5e-9;
groupTol = 2e-7;

nCurves = numel(d.curves);
values = cell(1,nCurves);
inRange = cell(1,nCurves);
isVarying = false(1,nCurves);
stableGroups = struct('y',{},'intervals',{});
unstableGroups = struct('y',{},'intervals',{});

for j = 1:nCurves
    c = d.curves(j);
    v = observable(c.y,coord,d.parameters);
    good = c.beta>=0 & c.beta<=2;
    values{j} = v;
    inRange{j} = good;
    if nnz(good) < 2, continue; end
    if max(v(good))-min(v(good)) >= constantTol
        isVarying(j) = true;
        continue
    end
    y0 = mean(v(good));
    [st,un] = constant_class_intervals(c,good);
    if ~isempty(st), stableGroups = add_constant_group(stableGroups,y0,st,groupTol); end
    if ~isempty(un), unstableGroups = add_constant_group(unstableGroups,y0,un,groupTol); end
end

% Stable parts first, unstable parts drawn on top
for j = find(isVarying)
    draw_curve_class(ax,d.curves(j),values{j},inRange{j},false,stableColor,'-',lineWidth);
end
draw_constant_groups(ax,stableGroups,stableColor,'-',lineWidth);
for j = find(isVarying)
    draw_curve_class(ax,d.curves(j),values{j},inRange{j},true,unstableColor,'--',lineWidth);
end
draw_constant_groups(ax,unstableGroups,unstableColor,'--',lineWidth);

% Event markers
for k = 1:numel(d.events)
    e = d.events(k);
    if isfinite(e.omega)                       % Hopf: filled if stability-changing
        marker = 'o';
        face = 'w';
        if e.stability_changing, face = 'k'; end
    elseif startsWith(e.name,'SN')             % saddle-node
        marker = 'd'; face = 'k';
    else                                       % boundary contact or branch end
        marker = 's'; face = 'w';
    end
    plot(ax,e.beta,observable(e.y,coord,d.parameters),'Color','k', ...
        'Marker',marker,'MarkerFaceColor',face,'MarkerSize',4.5, ...
        'LineWidth',.9,'LineStyle','none','HandleVisibility','off');
end
end

function draw_curve_class(ax,c,v,good,isUnstable,color,lineStyle,lw)
% Draw the segments of a branch that are stable (or unstable).
unstable = c.full_spec > 1e-8;
mask = good(1:end-1) & good(2:end) & (unstable(1:end-1)==isUnstable);
runs = logical_runs(mask);
for r = 1:size(runs,1)
    ids = runs(r,1):runs(r,2)+1;
    plot(ax,c.beta(ids),v(ids),'Color',color,'LineStyle',lineStyle, ...
        'LineWidth',lw,'HandleVisibility','off');
end
end

function draw_constant_groups(ax,groups,color,lineStyle,lw)
for g = 1:numel(groups)
    ints = merge_intervals(groups(g).intervals);
    for q = 1:size(ints,1)
        plot(ax,ints(q,:),[groups(g).y groups(g).y],'Color',color, ...
            'LineStyle',lineStyle,'LineWidth',lw,'HandleVisibility','off');
    end
end
end

function [stableIntervals,unstableIntervals] = constant_class_intervals(c,good)
% Beta intervals of a constant branch, split by stability.
stableIntervals = zeros(0,2);
unstableIntervals = zeros(0,2);
unstable = c.full_spec > 1e-8;
for k = 1:numel(c.beta)-1
    if ~(good(k) && good(k+1)), continue; end
    interval = sort([c.beta(k),c.beta(k+1)]);
    if diff(interval) < 1e-12, continue; end
    if unstable(k) || unstable(k+1)
        unstableIntervals(end+1,:) = interval; %#ok<AGROW>
    else
        stableIntervals(end+1,:) = interval; %#ok<AGROW>
    end
end
end

function groups = add_constant_group(groups,y0,intervals,tol)
% Add intervals to the group with the same constant value y0.
idx = find(abs([groups.y]-y0) <= tol,1);
if isempty(idx)
    groups(end+1).y = y0;
    groups(end).intervals = intervals;
else
    groups(idx).intervals = [groups(idx).intervals;intervals];
end
end

function out = merge_intervals(in)
% Merge overlapping or touching intervals.
in = sortrows(in,1);
tol = 2e-6;
out = in(1,:);
for k = 2:size(in,1)
    if in(k,1) <= out(end,2)+tol
        out(end,2) = max(out(end,2),in(k,2));
    else
        out(end+1,:) = in(k,:); %#ok<AGROW>
    end
end
end

function draw_envelopes(ax,envelopeResults,panel,coord)
% Minimum and maximum of each coordinate along stable periodic orbits.
switch coord
    case 'R',   loName = 'xRmin'; hiName = 'xRmax';
    case 'F',   loName = 'xFmin'; hiName = 'xFmax';
    case 'I',   loName = 'Imin';  hiName = 'Imax';
    case 'Phi', loName = 'Phimin'; hiName = 'Phimax';
end
color = [.00 .38 .68];
cycles = envelopeResults.cycles;
for k = 1:numel(cycles)
    c = cycles(k);
    if c.panel ~= panel, continue; end
    lo = c.(loName);
    hi = c.(hiName);
    if max(abs(hi-lo)) < 1e-6, continue; end   % zero-amplitude branch
    % c.stable: Floquet-stable and feasible (set in Calculate_Periodic_Orbits_Fig2_5)
    stable = logical(c.stable);
    % Connect only neighboring stable points (break at gaps in beta)
    pair = stable(1:end-1) & stable(2:end) & abs(diff(c.beta)) < .025;
    runs = logical_runs(pair);
    for r = 1:size(runs,1)
        ids = runs(r,1):runs(r,2)+1;
        plot(ax,c.beta(ids),lo(ids),'Color',color,'LineWidth',1.35,'HandleVisibility','off');
        plot(ax,c.beta(ids),hi(ids),'Color',color,'LineWidth',1.35,'HandleVisibility','off');
    end
end
end

function tf = show_cycles(envelopeMode,coord)
switch envelopeMode
    case 'publication', tf = strcmp(coord,'I');
    case 'stable',      tf = true;
    case 'none',        tf = false;
end
end

%% ========================================================================
%  Zoom insets
%  Inset contents and positions are tuned for the baseline parameters in
%  Table 1 and may need adjustment if parameters are changed.
%  ========================================================================

function add_event_insets(fig,parent,d,coord,envelopeResults,panel,showCycles)
E = d.events;

% Pairs of nearby Hopf or saddle-node events, closest pairs first
pairs = zeros(0,3);
for i = 1:numel(E)
    for j = i+1:numel(E)
        delta = abs(E(i).beta-E(j).beta);
        if delta>0.035 || delta<1e-10, continue; end
        vi = observable(E(i).y,coord,d.parameters);
        vj = observable(E(j).y,coord,d.parameters);
        if abs(vi-vj) > .15, continue; end
        isH = isfinite(E(i).omega) || isfinite(E(j).omega);
        isSN = startsWith(E(i).name,'SN') || startsWith(E(j).name,'SN');
        if isH || isSN, pairs(end+1,:) = [i j delta]; end %#ok<AGROW>
    end
end
pairs = sortrows(pairs,3);

used = [];
count = 0;
maxInsets = 2;

% Predefined inset containing a named group of events
[eventNames,position] = named_event_inset_spec(panel,coord);
if ~isempty(eventNames)
    ids = event_indices(E,eventNames);
    b = [E(ids).beta];
    v = arrayfun(@(e) observable(e.y,coord,d.parameters),E(ids));
    [xr,yr] = padded_event_limits(b,v);
    position = final_inset_position(coord,panel,1,true,position);
    draw_event_inset(fig,parent,d,coord,envelopeResults,panel,showCycles,xr,yr,position);
    used = ids;
    count = 1;
    maxInsets = 3;
end
if panel==2 && strcmp(coord,'R'), maxInsets = 3; end

% Additional insets for nearby event pairs
for k = 1:size(pairs,1)
    if count==maxInsets, break; end
    ids = pairs(k,1:2);
    if any(ismember(ids,used)), continue; end
    count = count+1;
    used = [used ids]; %#ok<AGROW>
    es = E(ids);
    b = [es.beta];
    v = arrayfun(@(e) observable(e.y,coord,d.parameters),es);
    bx = max(diff(sort(b)),1e-5);
    vy = max(diff(sort(v)),.003);
    xr = [min(b)-.65*bx max(b)+.65*bx];
    yr = [min(v)-.8*vy max(v)+.8*vy];
    % Panel 2, infection: frame the stable cycle born at H_R1_1
    if panel==2 && strcmp(coord,'I') && any(strcmp({es.name},'H_R1_1'))
        [cycleX,cycleY] = stable_cycle_limits(envelopeResults,panel,'H_R1_1');
        if ~isempty(cycleX), xr = cycleX; yr = cycleY; end
    end
    slot = [.18 .55; .18 .20; .57 .22];
    position = final_inset_position(coord,panel,count,false,[slot(count,:) .35 .24]);
    draw_event_inset(fig,parent,d,coord,envelopeResults,panel,showCycles,xr,yr,position);
end
end

function position = final_inset_position(coord,panel,insetIndex,isNamed,defaultPosition)
% Manually tuned inset positions, relative to the parent axes.
position = defaultPosition;

if isNamed
    switch coord
        case 'I'
            switch panel
                case 1, position = [.062256 .758269 .570641 .210675];
                case 3, position = [.090000 .762448 .550590 .195149];
                case 4, position = [.090846 .764507 .665590 .185149];
            end
        case 'Phi'
            switch panel
                case 1, position = [.276718 .274657 .676872 .199558];
                case 2, position = [.398410 .099701 .553846 .258093];
                case 3, position = [.278154 .269791 .669256 .197481];
                case 4, position = [.315462 .113881 .636795 .180851];
            end
    end
    return
end

% Unnamed insets: each row of spec is {panel, insetIndex, position}
switch coord
    case 'R'
        spec = {1,1,[.223179 .240328 .324897 .170821]
                 2,1,[.219872 .700119 .299256 .149567]
                 2,2,[.219872 .458537 .274462 .133409]
                 2,3,[.664154 .235343 .297359 .150860]
                 3,1,[.224718 .242388 .338769 .168236]
                 4,1,[.215231 .705761 .297590 .143412]
                 4,2,[.633308 .229910 .318949 .178627]};
    case 'F'
        spec = {1,1,[.148744 .473075 .327308 .181967]
                 2,1,[.210615 .673761 .316077 .199558]
                 2,2,[.215231 .317194 .317615 .198597]
                 3,1,[.148744 .471015 .331923 .195812]
                 4,1,[.192103 .651851 .336333 .181260]
                 4,2,[.196744 .338388 .328410 .168379]};
    case 'I'
        spec = {1,2,[.060846 .501403 .307256 .166107]
                 2,1,[.079564 .750687 .348462 .197481]
                 2,2,[.543872 .749552 .349769 .202755]
                 3,2,[.092103 .525463 .300231 .157749]
                 4,2,[.092103 .486866 .332821 .196582]};
    case 'Phi'
        spec = {1,2,[.082872 .576060 .324897 .157985]
                 2,2,[.067359 .671075 .299000 .181448]
                 2,3,[.452897 .806806 .295821 .139275]
                 3,2,[.093231 .567045 .333051 .180851]
                 4,2,[.072077 .692657 .300436 .169558]};
end
row = find([spec{:,1}]==panel & [spec{:,2}]==insetIndex,1);
if ~isempty(row), position = spec{row,3}; end
end

function [names,position] = named_event_inset_spec(panel,coord)
% Events shown together in the predefined inset, and its default position.
names = {};
position = [];
switch coord
    case 'I'
        switch panel
            case 1
                names = {'H1','BF1_R0','CR1','SNint','BR0_F1'};
                position = [.09 .54 .57 .27];
            case 3
                names = {'H1','BF1_R0','CR1','SNint'};
                position = [.09 .54 .55 .27];
            case 4
                names = {'CR1','H1','H_R1_1','H2','CF1','SNint'};
                position = [.06 .53 .64 .27];
        end
    case 'Phi'
        switch panel
            case {1,3}
                names = {'CR0','H1','BF1_R0','CR1','SNint','BR0_F1'};
                position = [.07 .53 .60 .28];
            case 2
                names = {'H_R1_1','CR1','CF1'};
                position = [.07 .53 .55 .28];
            case 4
                names = {'CR1','H1','H_R1_1','H2','CF1','SNint'};
                position = [.06 .53 .62 .28];
        end
end
end

function ids = event_indices(E,names)
allNames = {E.name};
ids = zeros(1,numel(names));
for k = 1:numel(names)
    id = find(strcmp(allNames,names{k}),1);
    if isempty(id), error('Event %s not found.',names{k}); end
    ids(k) = id;
end
end

function [xr,yr] = padded_event_limits(beta,value)
dx = max(max(beta)-min(beta),1e-4);
dy = max(max(value)-min(value),3e-3);
xr = [min(beta)-.09*dx, max(beta)+.09*dx];
yr = [min(value)-.18*dy, max(value)+.18*dy];
end

function draw_event_inset(fig,parent,d,coord,envelopeResults,panel,showCycles,xr,yr,relativePosition)
% Inset axes at relativePosition (relative to the parent axes), a frame
% around the zoomed region in the parent, and a connecting line.
pos = parent.Position;
ip = [pos(1)+relativePosition(1)*pos(3), pos(2)+relativePosition(2)*pos(4), ...
      relativePosition(3)*pos(3), relativePosition(4)*pos(4)];
ia = axes('Parent',fig,'Position',ip);
hold(ia,'on');
xlim(ia,xr); ylim(ia,yr);

for betaReference = [d.parameters.gamma,d.parameters.beta_baseline]
    if betaReference>xr(1) && betaReference<xr(2)
        xline(ia,betaReference,':','Color',[.45 .45 .45],'LineWidth',.75, ...
            'HandleVisibility','off');
    end
end
draw_projection(ia,d,coord);
if showCycles, draw_envelopes(ia,envelopeResults,panel,coord); end
set(ia,'FontName','Times New Roman','FontSize',6,'Box','on', ...
    'LineWidth',.8,'TickDir','in','Color','w','Layer','top');

rectangle(parent,'Position',[xr(1) yr(1) diff(xr) diff(yr)], ...
    'EdgeColor',[.5 .5 .5],'LineWidth',.5,'HandleVisibility','off');
px = pos(1)+(mean(xr)-parent.XLim(1))/diff(parent.XLim)*pos(3);
py = pos(2)+(mean(yr)-parent.YLim(1))/diff(parent.YLim)*pos(4);
annotation(fig,'line',[px ip(1)+ip(3)],[py ip(2)+ip(4)/2], ...
    'Color',[.5 .5 .5],'LineWidth',.5);
end

function [xr,yr] = stable_cycle_limits(envelopeResults,panel,eventName)
% Infection range of the stable part of the cycle branch born at eventName
% (empty if periodic orbits have not been computed).
xr = []; yr = [];
cycles = envelopeResults.cycles;
for k = 1:numel(cycles)
    c = cycles(k);
    if c.panel~=panel || ~strcmp(c.event,eventName), continue; end
    stable = logical(c.stable);
    x = c.beta(stable);
    y = [c.Imin(stable),c.Imax(stable)];
    dx = max(max(x)-min(x),1e-4);
    dy = max(max(y)-min(y),1e-4);
    xr = [min(x)-.10*dx, max(x)+.10*dx];
    yr = [min(y)-.10*dy, max(y)+.10*dy];
    return
end
end
