function Plot_Fig6
% Figure 6: Infection prevalence and protection coverage for two values of D.
% C_A is fixed and C_N = C_A + D.
% Run Plot_Fig6, Calculate_Periodic_Orbits_Fig6, then Plot_Fig6 again.

%% Parameters
par.beta_baseline = 1.4;
par.gamma = 0.3;
par.sigma_s = 0.3;
par.sigma_i = 0.25;
par.kR = 2;
par.kF = 0.4;
par.CI = 7;
par.CA = 1.4;
par.BC = 4.5;
par.p = 0.6;
par.alpha = 0.7;

Dvalues = [-0.3, 0.1];
betaMin = 0;
betaMax = 2;
nPoints = 1601;                      % base number of points per branch

rootDir = fileparts(mfilename('fullpath'));
sourceDir = fullfile(rootDir,'source_data');
figureDir = fullfile(rootDir,'generated_figures','D');
if ~exist(sourceDir,'dir'), mkdir(sourceDir); end
if ~exist(figureDir,'dir'), mkdir(figureDir); end

%% Equilibrium branches and bifurcation events
results = struct('Dvalues',Dvalues,'p',par.p,'alpha',par.alpha,'datasets',{{}});
for panel = 1:2
    prm = par;
    prm.D = Dvalues(panel);
    prm.CN = prm.CA+prm.D;
    p = model_parameters(prm,betaMin,betaMax);
    E = detect_events(p);
    C = equilibrium_curves(p,nPoints,E);
    results.datasets{panel} = struct('parameters',p,'curves',C,'events',E);
    write_event_table(E,fullfile(figureDir, ...
        sprintf('events_D_%s.csv',value_tag(p.D))));
    fprintf('D = %.2f: %d equilibrium bifurcation events\n',p.D,numel(E));
end
% Save equilibrium data for MatCont continuation.
save(fullfile(figureDir,'D_comparison_equilibrium_data.mat'),'results','-v7');

%% Periodic-orbit envelopes
envelopeFile = fullfile(sourceDir,'D_matcont_envelopes.mat');
if isfile(envelopeFile)
    load(envelopeFile,'envelopeResults');
else
    envelopeResults = struct('cycles',[]);
end
hasCycles = ~isempty(envelopeResults.cycles);

%% Figure 6
plotCoords = {'I','I','Phi','Phi'};
dataPanels = [1 2 1 2];
axesPos = [.085 .580 .390 .335;
           .575 .580 .390 .335;
           .085 .145 .390 .335;
           .575 .145 .390 .335];

fig = figure('Color','w','Units','centimeters','Position',[2 2 22 19], ...
    'Name','D comparison: I and Phi');
axesMain = gobjects(4,1);
for q = 1:4
    coord = plotCoords{q};
    panel = dataPanels(q);
    d = results.datasets{panel};
    showCycles = hasCycles && strcmp(coord,'I');

    ax = axes('Parent',fig,'Position',axesPos(q,:));
    axesMain(q) = ax;
    hold(ax,'on');
    xlim(ax,[0 2]); ylim(ax,[-.015 1.025]);

    draw_projection(ax,d,coord);
    if showCycles, draw_envelopes(ax,envelopeResults,panel); end

    xticks(ax,0:.4:2); yticks(ax,0:.2:1);
    xlabel(ax,'$\beta$','Interpreter','latex');
    if strcmp(coord,'I')
        ylabel(ax,'$I$','Interpreter','latex');
    else
        ylabel(ax,'$\Phi^*$','Interpreter','latex');
    end
    title(ax,sprintf('$(%c)\\quad D=%.1f$',char('a'+q-1),Dvalues(panel)), ...
        'Interpreter','latex','FontWeight','normal','FontSize',11);
    set(ax,'FontName','Times New Roman','FontSize',10,'TickLabelInterpreter','latex', ...
        'Box','on','LineWidth',.9,'Layer','top','TickDir','in');
    grid(ax,'on'); ax.GridAlpha = .12;

    % Reference transmission rates: gamma and beta_baseline.
    xline(ax,d.parameters.gamma,':','Color',[.32 .32 .32], ...
        'LineWidth',1.05,'HandleVisibility','off');
    xline(ax,d.parameters.beta_baseline,':','Color',[.32 .32 .32], ...
        'LineWidth',1.05,'HandleVisibility','off');
    if q==1
        text(ax,d.parameters.gamma-.025,.14, ...
            ['$\beta_c^{(0,0)}=',num2str(d.parameters.gamma,'%.1f'),'$'], ...
            'Interpreter','latex','Rotation',90,'FontSize',7.7, ...
            'Color',[.08 .08 .08],'HorizontalAlignment','center', ...
            'VerticalAlignment','middle','Clipping','on');
        text(ax,d.parameters.beta_baseline-.025,.28, ...
            ['$\beta=',num2str(d.parameters.beta_baseline,'%.1f'),'$'], ...
            'Interpreter','latex','Rotation',90,'FontSize',7.7, ...
            'Color',[.08 .08 .08],'HorizontalAlignment','center', ...
            'VerticalAlignment','middle','Clipping','on');
    end

    for s = inset_spec(panel,coord)
        draw_named_inset(fig,ax,d,coord,envelopeResults,panel,showCycles,s);
    end
end

% Legend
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
if hasCycles
    h(7) = plot(ax,nan,nan,'-','Color',[0 .38 .68],'LineWidth',1.5);
    legendText{7} = 'Stable cycle envelope';
end
lg = legend(ax,h,legendText,'NumColumns',4,'Box','off','FontSize',7.5);
lg.Units = 'normalized';
lg.Position = [.15 .004 .72 .052];

drawnow;
stem = fullfile(figureDir,'beta_D_compare_I_Phi_2x2');
savefig(fig,[stem '.fig']);
exportgraphics(fig,[stem '.png'],'Resolution',300);
exportgraphics(fig,[stem '.pdf'],'ContentType','vector');
fprintf('Figure 6 saved in %s\n',figureDir);
end

%% Model and equilibria

function p = model_parameters(par,betaMin,betaMax)
% Payoff-determined aggregate values at interior equilibria.
p = par;
p.beta_min = betaMin;
p.beta_max = betaMax;
p.K = p.CI*(1-p.sigma_s);                          % risk coefficient in Delta_R
p.Phi0 = (p.BC+p.K)/(2*p.BC+p.K*(1-p.sigma_i));    % Phi*
p.I0 = -p.D/(p.BC*(2*p.Phi0-1));    % I*
% Range of x_R ensuring 0 <= x_F <= 1.
p.rlo = max(0,(p.Phi0-(1-p.p))/p.p);
p.rhi = min(1,p.Phi0/p.p);
% Check feasibility of the payoff-determined interior values.
p.hasInterior = p.I0>0 && p.I0<1 && p.rlo<p.rhi;
end

function C = equilibrium_curves(p,nPoints,E)
% Parameterize corner branches by beta and other branches by a behavioral fraction.
C = repmat(empty_curve(),0,1);

for r = 0:1
    for f = 0:1
        th = corner_threshold(r,f,p);
        bs = unique([linspace(p.beta_min,p.beta_max,nPoints), ...
            th,th+1e-7,p.beta_baseline,[E.beta]]);
        bs = bs(bs>=p.beta_min & bs<=p.beta_max);

        % Disease-free branch
        c = empty_curve();
        for b = bs
            c = add_point(c,b,[zeros(4,1);r;f;0],p);
        end
        C(end+1) = c;

        % Endemic branch
        c = empty_curve();
        for b = bs(bs>th)
            c = add_point(c,b,corner_equilibrium(r,f,b,p),p);
        end
        C(end+1) = c;
    end
end

% R0/R1 and F0/F1 fix the indicated class at 0/1; INT is fully interior.
for item = {'R0','R1','F0','F1','INT'}
    kind = item{1};
    if strcmp(kind,'INT')
        if ~p.hasInterior, continue; end
        lo = p.rlo; hi = p.rhi;
    else
        lo = 0; hi = 1;
    end
    xx = linspace(lo,hi,nPoints);
    if strcmp(kind,'R1')
        xx = [xx,linspace(0,.10,nPoints)];      % extra resolution near x_F = 0
    end
    % Refine the grid near detected events.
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
% Store the equilibrium and spectral abscissa.
c.beta(end+1) = b;
c.y(:,end+1) = y;
c.full_spec(end+1) = max(real(spectrum(y,b,p)));
end

function [b,y] = behavior_branch(kind,x,p)
% Parameterized equilibrium branch; NaN beta denotes an infeasible point.
switch kind
    case 'R0',  r = 0; f = x;
    case 'R1',  r = 1; f = x;
    case 'F0',  r = x; f = 0;
    case 'F1',  r = x; f = 1;
    case 'INT', r = x; f = (p.Phi0-p.p*x)/(1-p.p);
end
Phi = p.p*r+(1-p.p)*f;

% Infection prevalence from payoff balance.
if strcmp(kind,'INT')
    I = p.I0;    % Delta_R = Delta_F = 0
elseif kind(1)=='R'    % Delta_F = 0
    % For D > 0, positive prevalence requires Phi < 1/2.
    if abs(2*Phi-1) <= 1e-12, b = nan; y = []; return; end
    I = -p.D/(p.BC*(2*Phi-1));
else    % Delta_R = 0
    I = -p.D/(p.K*(1-(1-p.sigma_i)*Phi));
end
[b,y] = prescribed_behavior_equilibrium(r,f,I,p);
end

function [b,y] = prescribed_behavior_equilibrium(r,f,I,p)
% Solve the infection balance for q = beta*Lambda, then recover beta.
b = nan; y = [];
if I<=0 || I>=1, return; end
fun = @(q) sum(infected_given_q(q,I,r,f,p))-I;
hi = 1;
while fun(hi) < 0, hi = 2*hi; end    % Bracket the root.
q = fzero(fun,[0 hi],optimset('TolX',1e-12,'Display','off'));
ii = infected_given_q(q,I,r,f,p);
b = q/(ii(1)+ii(3)+p.sigma_i*(ii(2)+ii(4)));
y = [ii;r;f;I];
end

function infected = infected_given_q(q,I,r,f,p)
% Infected compartments from the 2x2 linear balance in each class.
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
% Invasion threshold at the disease-free corner.
Phi = p.p*r+(1-p.p)*f;
th = p.gamma/(1-(1-p.sigma_s*p.sigma_i)*Phi);
end

function y = corner_equilibrium(r,f,b,p)
% Endemic equilibrium at a behavioral corner.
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
% Reduced seven-dimensional system with bidirectional switching (B0 = 0).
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
% Jacobian eigenvalues using centered finite differences.
J = zeros(7);
for j = 1:7
    h = 1e-6*max(1,abs(y(j)));
    yp = y; ym = y;
    yp(j) = yp(j)+h; ym(j) = ym(j)-h;
    J(:,j) = (rhs(yp,b,p)-rhs(ym,b,p))/(2*h);
end
ev = eig(J);
end

%% Bifurcation events

function E = detect_events(p)
% Event names:
% CR0/CR1/CF0/CF1: interior branch boundary contacts.
% SNint/SNR0/...: candidate folds.
% H1/H2/...: interior Hopf points.
% BF*_R*/BR*_F*: boundary branch contacts with corners.
% H_R1_1/...: boundary Hopf points.
E = repmat(empty_event(),1,0);
boundaryKinds = {'R0','R1','F0','F1'};

% Boundary contacts of the interior branch
if p.hasInterior
    tol = 2e-8;
    for x = [p.rlo,p.rhi]
        [b,y] = behavior_branch('INT',x,p);
        if ~beta_in_range(b,p), continue; end
        if abs(y(5))   <= tol, E(end+1) = make_event('CR0','INT',x,p); end
        if abs(y(5)-1) <= tol, E(end+1) = make_event('CR1','INT',x,p); end
        if abs(y(6))   <= tol, E(end+1) = make_event('CF0','INT',x,p); end
        if abs(y(6)-1) <= tol, E(end+1) = make_event('CF1','INT',x,p); end
    end
end

% Candidate folds
foldKinds = boundaryKinds;
if p.hasInterior, foldKinds = ['INT',boundaryKinds]; end
for item = foldKinds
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
if p.hasInterior
    H = find_hopf_events('INT',p);
    for j = 1:numel(H), H(j).name = sprintf('H%d',j); end
    E = [E,H];
end

% Boundary branch contacts with corners
for item = boundaryKinds
    kind = item{1};
    for x = [0,1]
        b = branch_beta(kind,x,p);
        if ~beta_in_range(b,p), continue; end
        if kind(1)=='R'
            name = sprintf('BF%d_%s',x,kind);
        else
            name = sprintf('BR%d_%s',x,kind);
        end
        E(end+1) = make_event(name,kind,x,p);
    end
end

% Hopf points on boundary branches
for item = boundaryKinds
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
tf = b>=p.beta_min-1e-9 && b<=p.beta_max+1e-9;
end

function [lo,hi] = feasible_interval(kind,p)
% Feasible branch parameter interval; NaN if empty.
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
% Candidate folds from local extrema of beta along the branch.
F = repmat(empty_event(),1,0);
[lo,hi] = feasible_interval(kind,p);
if isnan(lo), return; end

xx = linspace(lo,hi,2401);
bb = arrayfun(@(x) branch_beta(kind,x,p),xx);
runs = logical_runs(isfinite(bb));

% Detect changes in the sign of beta increments.
candidates = [];
for rr = 1:size(runs,1)
    ids = runs(rr,1):runs(rr,2);
    if numel(ids) < 5, continue; end
    bseg = bb(ids);
    for k = 2:numel(ids)-1
        if (bseg(k)-bseg(k-1))*(bseg(k+1)-bseg(k)) < 0
            candidates(end+1) = ids(k);
        end
    end
end

% Refine candidate folds with fminbnd.
opts = optimset('TolX',1e-11,'Display','off');
xFound = [];
for idx = candidates
    if bb(idx)<bb(idx-1) && bb(idx)<bb(idx+1)
        obj = @(z) branch_beta(kind,z,p);
    else
        obj = @(z) -branch_beta(kind,z,p);
    end
    x = fminbnd(obj,xx(idx-1),xx(idx+1),opts);
    if ~beta_in_range(branch_beta(kind,x,p),p), continue; end
    endpointTol = 1e-7*max(1,hi-lo);
    if abs(x-lo)<=endpointTol || abs(x-hi)<=endpointTol, continue; end
    if any(abs(x-xFound) < 5e-7), continue; end
    xFound(end+1) = x;
    F(end+1) = make_event('SN',kind,x,p);
end
F = sort_by_beta(F);
end

function E = find_hopf_events(kind,p)
% Locate complex eigenvalue crossings of the imaginary axis.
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
    if isempty(ev1) || isempty(ev2), continue; end
    c1 = upper_complex(ev1,omegaMin);
    c2 = upper_complex(ev2,omegaMin);
    if isempty(c1) || isempty(c2), continue; end

    for k = 1:numel(c1)
        % Match eigenvalues at adjacent points.
        [distance,m] = min(abs(c2-c1(k)));
        if distance > matchTol, continue; end
        if real(c1(k))*real(c2(m)) > 0, continue; end

        % Locate the crossing.
        lambdaRef = (c1(k)+c2(m))/2;
        f1 = tracked_real(kind,x1,p,lambdaRef,omegaMin);
        f2 = tracked_real(kind,x2,p,lambdaRef,omegaMin);
        if f1*f2 > 0, continue; end
        xH = fzero(@(z) tracked_real(kind,z,p,lambdaRef,omegaMin),[x1 x2],opts);
        [b,y] = behavior_branch(kind,xH,p);
        if ~beta_in_range(b,p), continue; end

        % Check for a single critical conjugate pair.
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

        % Check transversality with respect to beta.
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
            E(end+1) = e;
        end
    end
end
E = sort_by_beta(E);
end

function ev = branch_spectrum(kind,x,p)
[b,y] = behavior_branch(kind,x,p);
if isnan(b)
    ev = [];
else
    ev = spectrum(y,b,p);
end
end

function c = upper_complex(ev,omegaMin)
% Upper-half-plane eigenvalues sorted by imaginary part.
c = ev(imag(ev) > omegaMin);
[~,order] = sort(imag(c));
c = c(order);
end

function v = tracked_real(kind,x,p,lambdaRef,omegaMin)
c = upper_complex(branch_spectrum(kind,x,p),omegaMin);
[~,idx] = min(abs(c-lambdaRef));
v = real(c(idx));
end

function rho = hopf_crossing_speed(kind,xH,p,lambdaH,lo,hi,omegaMin)
% Estimate d Re(lambda)/d beta by finite differences along the branch.
h = min(2e-5,max(2e-7,1e-4*(hi-lo)));
xm = max(lo,xH-h);
xp = min(hi,xH+h);
rho = (tracked_real(kind,xp,p,lambdaH,omegaMin)-tracked_real(kind,xm,p,lambdaH,omegaMin)) ...
    /(branch_beta(kind,xp,p)-branch_beta(kind,xm,p));
end

function runs = logical_runs(mask)
% Start and end indices of contiguous true entries.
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

%% Plotting

function v = observable(y,coord,p)
switch coord
    case 'R',   v = y(5,:);
    case 'F',   v = y(6,:);
    case 'I',   v = sum(y(1:4,:),1);
    case 'Phi', v = p.p*y(5,:)+(1-p.p)*y(6,:);
end
end

function draw_projection(ax,d,coord)
% Merge overlapping constant branches separately by stability class.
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

% Draw unstable segments over stable segments.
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
    if isfinite(e.omega)    % Hopf
        marker = 'o';
        face = 'w';
        if e.stability_changing, face = 'k'; end
    elseif startsWith(e.name,'SN')    % candidate fold
        marker = 'd'; face = 'k';
    else    % boundary contact
        marker = 's'; face = 'w';
    end
    plot(ax,e.beta,observable(e.y,coord,d.parameters),'Color','k', ...
        'Marker',marker,'MarkerFaceColor',face,'MarkerSize',4.5, ...
        'LineWidth',.9,'LineStyle','none','HandleVisibility','off');
end
end

function draw_curve_class(ax,c,v,good,isUnstable,color,lineStyle,lw)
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
% Split constant-branch intervals by stability.
stableIntervals = zeros(0,2);
unstableIntervals = zeros(0,2);
unstable = c.full_spec > 1e-8;
for k = 1:numel(c.beta)-1
    if ~(good(k) && good(k+1)), continue; end
    interval = sort([c.beta(k),c.beta(k+1)]);
    if diff(interval) < 1e-12, continue; end
    if unstable(k) || unstable(k+1)
        unstableIntervals(end+1,:) = interval;
    else
        stableIntervals(end+1,:) = interval;
    end
end
end

function groups = add_constant_group(groups,y0,intervals,tol)
idx = find(abs([groups.y]-y0) <= tol,1);
if isempty(idx)
    groups(end+1).y = y0;
    groups(end).intervals = intervals;
else
    groups(idx).intervals = [groups(idx).intervals;intervals];
end
end

function out = merge_intervals(in)
% Merge overlapping or adjacent intervals.
in = sortrows(in,1);
tol = 2e-6;
out = in(1,:);
for k = 2:size(in,1)
    if in(k,1) <= out(end,2)+tol
        out(end,2) = max(out(end,2),in(k,2));
    else
        out(end+1,:) = in(k,:);
    end
end
end

function tag = value_tag(x)
% Filename tag (e.g., -0.3 -> m0p300).
tag = strrep(strrep(strrep(sprintf('%+.3f',x),'-','m'),'+','p'),'.','p');
end

function draw_envelopes(ax,envelopeResults,panel)
% Infection extrema along numerically stable periodic orbits.
color = [.00 .38 .68];
cycles = envelopeResults.cycles;
for k = 1:numel(cycles)
    c = cycles(k);
    if c.panel ~= panel, continue; end
    if max(abs(c.Imax-c.Imin)) < 1e-6, continue; end    % negligible infection amplitude
    stable = logical(c.stable);
    % Connect adjacent stable points without bridging large beta gaps.
    pair = stable(1:end-1) & stable(2:end) & abs(diff(c.beta)) < .025;
    runs = logical_runs(pair);
    for r = 1:size(runs,1)
        ids = runs(r,1):runs(r,2)+1;
        plot(ax,c.beta(ids),c.Imin(ids),'Color',color,'LineWidth',1.35,'HandleVisibility','off');
        plot(ax,c.beta(ids),c.Imax(ids),'Color',color,'LineWidth',1.35,'HandleVisibility','off');
    end
end
end

%% Zoom insets
% Inset layouts are specific to the plotted parameter settings.

function spec = inset_spec(panel,coord)
% Insets for D = -0.3, with positions in normalized figure coordinates.
% cycleEvents selects cycle branches included in the inset limits.
spec = struct('names',{},'cycleEvents',{},'position',{});
if panel ~= 1, return; end
switch coord
    case 'I'
        spec(1) = struct('names',{{'CR1','H1','H2'}}, ...
            'cycleEvents',{{'H1','H2'}},'position',[0.1168 0.7972 0.1482 0.0938]);
        spec(2) = struct('names',{{'H_R1_1','CF1','SNint'}}, ...
            'cycleEvents',{{}},'position',[0.3207 0.8358 0.1243 0.0625]);
    case 'Phi'
        spec(1) = struct('names',{{'CR1','H1','H2','H_R1_1','CF1','SNint'}}, ...
            'cycleEvents',{{}},'position',[0.1166 0.3912 0.1937 0.0634]);
end
end

function draw_named_inset(fig,parent,d,coord,envelopeResults,panel,showCycles,spec)
% Draw an inset around selected events and cycle ranges.
E = d.events;
es = E(event_indices(E,spec.names));
b = [es.beta];
v = arrayfun(@(e) observable(e.y,coord,d.parameters),es);
dx = max(max(b)-min(b),1e-4);
dy = max(max(v)-min(v),.003);
xr = [min(b)-.12*dx, max(b)+.12*dx];
yr = [min(v)-.22*dy, max(v)+.22*dy];

betaReference = d.parameters.beta_baseline;
if ~isempty(spec.cycleEvents) && showCycles
    [cycleX,cycleY] = stable_cycle_limits(envelopeResults,panel,spec.cycleEvents,betaReference);
    xr = [min(xr(1),cycleX(1)), max(xr(2),cycleX(2))];
    yr = [min(yr(1),cycleY(1)), max(yr(2),cycleY(2))];
end
% Include the nearby baseline transmission rate.
if betaReference>xr(2) && betaReference<=max(b)+.35*dx
    xr(2) = betaReference+.05*dx;
end

ip = spec.position;
ia = axes('Parent',fig,'Position',ip);
hold(ia,'on');
xlim(ia,xr); ylim(ia,yr);
draw_projection(ia,d,coord);
if showCycles, draw_envelopes(ia,envelopeResults,panel); end
if betaReference>=xr(1) && betaReference<=xr(2)
    xline(ia,betaReference,':','Color',[.32 .32 .32],'LineWidth',.8, ...
        'HandleVisibility','off');
end
set(ia,'FontName','Times New Roman','FontSize',6,'Box','on', ...
    'LineWidth',.8,'TickDir','in','Color','w','Layer','top');

pos = parent.Position;
rectangle(parent,'Position',[xr(1) yr(1) diff(xr) diff(yr)], ...
    'EdgeColor',[.5 .5 .5],'LineWidth',.5,'HandleVisibility','off');
px = pos(1)+(mean(xr)-parent.XLim(1))/diff(parent.XLim)*pos(3);
py = pos(2)+(mean(yr)-parent.YLim(1))/diff(parent.YLim)*pos(4);
annotation(fig,'line',[px ip(1)+ip(3)],[py ip(2)+ip(4)/2], ...
    'Color',[.5 .5 .5],'LineWidth',.5);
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

function [xr,yr] = stable_cycle_limits(envelopeResults,panel,eventNames,betaReference)
% Beta and infection ranges of the selected stable cycles.
x = []; ylo = []; yhi = [];
cycles = envelopeResults.cycles;
for k = 1:numel(cycles)
    c = cycles(k);
    if c.panel~=panel || ~ismember(c.event,eventNames), continue; end
    stable = logical(c.stable);
    x = [x, c.beta(stable)];
    ylo = [ylo, c.Imin(stable)];
    yhi = [yhi, c.Imax(stable)];
end
dx = max(max(x)-min(x),1e-4);
dy = max(max(yhi)-min(ylo),1e-4);
xr = [min(x)-.10*dx, max(x)+.10*dx];
if betaReference>max(x) && betaReference<=max(x)+.50*dx
    xr(2) = betaReference+.08*dx;
end
yr = [min(ylo)-.10*dy, max(yhi)+.10*dy];
end
