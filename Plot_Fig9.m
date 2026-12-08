function [fig,D] = Plot_Fig9(writeOutput)
%PLOT_FIG9 Compare Case I and Case II from matched initial coverage.
%   [fig,D] = Plot_Fig9() returns the two-panel figure and its data.
%   Plot_Fig9(true) also writes the figure and source data to the package.
%   A and B have the same initial aggregate coverage, infection prevalence
%   and perceived risk. They differ in the allocation of protection.
%   The curves in panel (a) show asymptotic dynamics, after transients.
%   Case I and Case II are independent model settings (no mixing parameter).
%   All four initial-state/rule combinations are integrated directly.
%   The Case II cycle is checked for closure, Floquet stability and
%   attraction from B using successive full-state Poincare crossings.
%   A validated high-accuracy reference orbit is displayed over 3 periods.
%   No additional toolbox or cached numerical data file is required.

    arguments
        writeOutput (1,1) logical = false
    end

    D = compare_rules(baseline_parameters());
    fig = draw_figure(D);
    if writeOutput
        write_figure_data(fig,D);
    end
end

function write_figure_data(fig,D)
rootDir = fileparts(mfilename('fullpath'));
sourceDir = fullfile(rootDir,'source_data');
figureDir = fullfile(rootDir,'generated_figures','switching');
if ~isfolder(sourceDir), mkdir(sourceDir); end
if ~isfolder(figureDir), mkdir(figureDir); end

stateNames = {'InR','IaR','InF','IaF','xR','xF','M'};
Y = [D.y0 D.eqI D.eqII].';
states = array2table(Y,'VariableNames',stateNames);
state = ["initial_A"; "initial_B"; "case_I_equilibrium"; "case_II_equilibrium"];
states = addvars(states,state,'Before',1);
states.I = sum(Y(:,1:4),2);
states.Phi = D.par.p*Y(:,5)+(1-D.par.p)*Y(:,6);
writetable(states,fullfile(sourceDir,'Fig9_states.csv'));

cycle = array2table(D.cycleY.','VariableNames',stateNames);
cycle = addvars(cycle,D.t(:),'Before',1,'NewVariableNames','time');
cycle.I = D.I(:);
cycle.Phi = D.Phi(:);
writetable(cycle,fullfile(sourceDir,'Fig9_cycle.csv'));
save(fullfile(sourceDir,'Fig9_data.mat'),'D');

stem = fullfile(figureDir,'switching_mechanisms');
savefig(fig,[stem '.fig']);
print(fig,[stem '.pdf'],'-dpdf','-vector');
exportgraphics(fig,[stem '.png'],'Resolution',300);
end

function par = baseline_parameters()
par = struct('beta',1.4,'gamma',0.3,'sigma_s',0.3,'sigma_i',0.25,'p',0.6, ...
    'kR',2,'kF',0.4,'CI',7,'CA',1.4,'CN',1.2,'BC',4.5,'B0',0,'alpha',0.7, ...
    'switchingCase',1);
end

function [uR,vR,uF,vF] = switching_rates(xR,xF,M,Phi,par)
% Case I: bidirectional switching; Case II: payoff-improving switching.
K = par.CI*(1-par.sigma_s);
H = 1-(1-par.sigma_i)*Phi;
W = par.B0+par.BC*M;
dR = par.CN-par.CA+K*M*H;
dF = par.CN-par.CA+W*(2*Phi-1);
switch par.switchingCase
    case 1
        uR = par.kR*xR*(par.CN+K*M*H);
        vR = par.kR*(1-xR)*par.CA;
        uF = par.kF*xF*(par.CN+W*Phi);
        vF = par.kF*(1-xF)*(par.CA+W*(1-Phi));
    case 2
        uR = par.kR*xR*max(dR,0);
        vR = par.kR*(1-xR)*max(-dR,0);
        uF = par.kF*xF*max(dF,0);
        vF = par.kF*(1-xF)*max(-dF,0);
    otherwise
        error('switchingCase must be 1 or 2.');
end
end

function dy = rhs(~,y,par)
nr = y(1); ar = y(2); nf = y(3); af = y(4);
% Evaluate the actual seven-dimensional vector field without clipping.
% Feasibility is checked separately on the numerical solutions.
xR = y(5); xF = y(6); M = y(7);
p = par.p;
Lambda = nr+nf+par.sigma_i*(ar+af);
I = nr+ar+nf+af;
Phi = p*xR+(1-p)*xF;
K = par.CI*(1-par.sigma_s);
[uR,vR,uF,vF] = switching_rates(xR,xF,M,Phi,par);
dR = par.CN-par.CA+K*M*(1-(1-par.sigma_i)*Phi);
dF = par.CN-par.CA+(par.B0+par.BC*M)*(2*Phi-1);
b = par.beta; ss = par.sigma_s; g = par.gamma;
dy = [b*Lambda*(p*(1-xR)-nr)-g*nr-uR*nr+vR*ar;
      b*ss*Lambda*(p*xR-ar)-g*ar+uR*nr-vR*ar;
      b*Lambda*((1-p)*(1-xF)-nf)-g*nf-uF*nf+vF*af;
      b*ss*Lambda*((1-p)*xF-af)-g*af+uF*nf-vF*af;
      par.kR*xR*(1-xR)*dR;
      par.kF*xF*(1-xF)*dF;
      par.alpha*(I-M)];
end

function y0 = initial_state(v,p)
% v = [x_R, x_F, I, M]; infections split by class size and behavior
xR = v(1); xF = v(2); I0 = v(3); M0 = v(4);
y0 = [I0*p*(1-xR); I0*p*xR; I0*(1-p)*(1-xF); I0*(1-p)*xF; xR; xF; M0];
end

function D = compare_rules(base)
% Panels (a), (b): alpha = 0.26, beta = 1.10. Initial states A and B have the
% same total protection Phi(0) = 0.69, prevalence 0.08 and perceived risk
% 0.10; only the allocation between the classes differs.
par = base; par.alpha = 0.26; par.beta = 1.10;
p = par.p;
D.par = rmfield(par,'switchingCase'); D.coverage0 = 0.69; I0 = 0.08; M0 = 0.10;
D.I0 = I0; D.M0 = M0;
xF0 = [0.70 0.90];
D.x0 = [(D.coverage0-(1-p)*xF0)/p; xF0];          % column 1 = A, column 2 = B
D.y0 = [initial_state([D.x0(:,1).' I0 M0],p), ...
        initial_state([D.x0(:,2).' I0 M0],p)];
check_feasibility(D.y0,p,'Initial states');
assert(max(abs(p*D.x0(1,:)+(1-p)*D.x0(2,:)-D.coverage0))<1e-12);
assert(max(abs(sum(D.y0(1:4,:),1)-I0))<1e-12);
assert(max(abs(D.y0(7,:)-M0))<1e-12);
fprintf('Comparing the two switching mechanisms at beta=%.2f, alpha=%.2f.\n',par.beta,par.alpha);

% ---- two-way rule: both initial states ----
pI = par; pI.switchingCase = 1;
optsI = odeset('RelTol',1e-10,'AbsTol',1e-12);
endI = zeros(7,2);
for k = 1:2
    sol = ode15s(@(t,y) rhs(t,y,pI),[0 20000],D.y0(:,k),optsI);
    tail = deval(sol,linspace(19000,20000,2001));
    check_feasibility(sol.y,p,'Case I trajectory');
    assert(max(max(tail,[],2)-min(tail,[],2))<1e-6, ...
        'Case I: state %d has not settled in all seven variables.',k);
    endI(:,k) = sol.y(:,end);
    assert(norm(rhs(0,endI(:,k),pI),inf)<1e-8,'Case I equilibrium residual is too large.');
end
assert(norm(endI(:,1)-endI(:,2),inf)<1e-5,'Two-way rule: A and B reached different states.');
D.eqI = endI(:,1);
D.eqI_fromBoth = endI;
D.caseIResidual = norm(rhs(0,D.eqI,pI),inf);
fprintf('Case I: convergence from A and B verified.\n');

% ---- payoff-improving rule, state A: boundary equilibrium ----
pII = par; pII.switchingCase = 2;
D.eqII = boundary_equilibrium_II(pII);
optsA = odeset('RelTol',2e-10,'AbsTol',2e-12,'MaxStep',2);
sol = ode45(@(t,y) rhs(t,y,pII),[0 16000],D.y0(:,1),optsA);
assert(norm(sol.y(:,end)-D.eqII,inf)<1e-5, ...
    'Payoff-improving rule: state A did not reach the boundary equilibrium.');
check_feasibility(sol.y,p,'Case II trajectory from A');
D.eqII_fromA = sol.y(:,end);
D.caseII_A_error = norm(D.eqII_fromA-D.eqII,inf);
fprintf('Case II: convergence from A verified.\n');

% ---- Case II: independently check the reference periodic orbit ----
% The reference seed is NOT the initial state B.  Its attraction from B is
% verified separately below, before it is used to draw the figure.
seedZ = [0.08650022506290254; 0.04811321730680113; 0.01573180927269244; ...
         0.03750409228172671; 0.05897956644697955; 1.83675803643060100; ...
         0.14278095530210040];                      % x_R, x_F given as log-odds
seed = [seedZ(1:4); 1./(1+exp(-seedZ(5:6))); seedZ(7)];
T = 33.65714895353371;
cycOpts = odeset('RelTol',2e-12,'AbsTol',2e-14,'MaxStep',0.25);
orbit = ode45(@(t,y) rhs(t,y,pII),[0 T],seed,cycOpts);
D.closure = norm(orbit.y(:,end)-seed,inf);
assert(D.closure<2e-6,'The payoff-improving orbit did not close over one period.');
D.t = linspace(0,T,1601);
% Evaluate the high-accuracy adaptive solution at the plotting grid.
Y = deval(orbit,D.t);
% Cross-check the orbit using a second integration method.
Yrk = rk4_fixed(pII,seed,D.t,0.002);
D.orbitCrossCheck = max(abs(Y(:)-Yrk(:)));
assert(D.orbitCrossCheck<2e-6,'Adaptive and fixed-step cycle calculations disagree.');
check_feasibility(Y,p,'Case II reference orbit');
D.cycleY = Y; D.cycleSeed = seed;
D.I = sum(Y(1:4,:),1); D.xR = Y(5,:); D.xF = Y(6,:);
assert(all([D.xR D.xF]>0 & [D.xR D.xF]<1),'The cycle must stay in the interior.');
D.period = T;
D.meanI = trapz(D.t,D.I)/T;
D.Phi = p*D.xR+(1-p)*D.xF;
D.M = Y(7,:);
D.meanPhi = trapz(D.t,D.Phi)/T;
D.meanM = trapz(D.t,D.M)/T;
D.riskWeightedPhi = trapz(D.t,D.M.*D.Phi)/trapz(D.t,D.M);
D.payoffMeanR = trapz(D.t,par.CN-par.CA+par.CI*(1-par.sigma_s)* ...
    D.M.*(1-(1-par.sigma_i)*D.Phi))/T;
D.payoffMeanF = trapz(D.t,par.CN-par.CA+(par.B0+par.BC*D.M).*(2*D.Phi-1))/T;
assert(max(abs([D.payoffMeanR,D.payoffMeanF,D.meanM-D.meanI]))<2e-6, ...
    'Periodic payoff/risk balances failed.');
% The explicit aggregate formulas apply to B0=0.
assert(par.B0==0,'The explicit periodic-average formulas require B0=0.');
K = par.CI*(1-par.sigma_s); gap = par.CN-par.CA;
D.theoryPhi = (par.BC+K)/(2*par.BC+K*(1-par.sigma_i));
D.theoryI = -gap*(2*par.BC+K*(1-par.sigma_i))/(par.BC*K*(1+par.sigma_i));
assert(max(abs([D.meanI-D.theoryI,D.riskWeightedPhi-D.theoryPhi]))<2e-6, ...
    'The periodic averages disagree with the payoff-balance formulas.');
% Check Floquet multipliers at two finite-difference perturbation sizes.
[D.modulus,D.floquetMultipliers,D.phaseMultiplier] = leading_floquet(pII,seed,T,cycOpts,1e-6);
[modulusFine,muFine,phaseFine] = leading_floquet(pII,seed,T,cycOpts,5e-7);
D.floquetModulusFine = modulusFine;
D.floquetMultipliersFine = muFine; D.phaseMultiplierFine = phaseFine;
assert(abs(D.modulus-modulusFine)<5e-4,'Floquet modulus is sensitive to the difference step.');
assert(max(D.modulus,modulusFine)<1-1e-6,'The cycle failed the Floquet stability check.');
fprintf('Case II: reference orbit closure and Floquet checks passed.\n');

% ---- Case II, state B: verify convergence from the actual initial state ----
% A cycle can attract slowly when a Floquet multiplier is close to 1.
% Integrate in blocks so long trajectories do not accumulate in memory.
% Use the upward x_R=seed(5) section to remove phase ambiguity.  Require
% agreement in all seven variables and period over five successive returns.
D.Bconvergence = verify_B_convergence(pII,D.y0(:,2),seed,T);
assert(D.Bconvergence.converged,'Initial state B did not converge to the reference orbit.');
% The reference orbit, rather than a finite-transient tail, is used for
% display only after the direct convergence check above has succeeded.

fprintf('(a,b) Two-way, A and B: I = %.4f, x_R = %.4f, x_F = %.4f, Phi = %.4f\n', ...
    sum(D.eqI(1:4)),D.eqI(5),D.eqI(6),p*D.eqI(5)+(1-p)*D.eqI(6));
fprintf('(a,b) Payoff-improving, A: I = %.4f, x_R = %.4f, x_F = %.4f\n', ...
    sum(D.eqII(1:4)),D.eqII(5),D.eqII(6));
fprintf(['(a,b) Payoff-improving, B: period %.4f, I in [%.4f, %.4f], mean %.5f, ' ...
    'closure %.1e, largest nontrivial Floquet modulus %.5f\n'], ...
    T,min(D.I),max(D.I),D.meanI,D.closure,D.modulus);
fprintf('Case II, B: verified at t = %.0f; section error %.3e; period error %.3e\n', ...
    D.Bconvergence.integrationTime,D.Bconvergence.stateError,D.Bconvergence.periodError);
fprintf('Periodic averages: mean Phi = %.8f, risk-weighted Phi = %.8f\n', ...
    D.meanPhi,D.riskWeightedPhi);
fprintf('Payoff-balance predictions: I = %.8f, Phi = %.8f\n',D.theoryI,D.theoryPhi);
end

function out = verify_B_convergence(par,y0,seed,T)
% Verify attraction using full-state returns to a transverse section.
fseed = rhs(0,seed,par);
assert(fseed(5)>1e-4,'The reference section must be crossed transversely upwards.');
opts = odeset('RelTol',2e-10,'AbsTol',2e-12,'MaxStep',1, ...
    'Events',@(t,y) section_event(t,y,seed(5)));
block = 5000; maxTime = 80000; nReturns = 5;
stateTol = 2e-5; periodTol = 2e-3;
tNow = 0; yNow = y0; times = []; states = zeros(0,7);
out = struct('converged',false,'integrationTime',0,'stateError',Inf, ...
    'periodError',Inf,'sectionTimes',[],'sectionStates',[], ...
    'stateTolerance',stateTol,'periodTolerance',periodTol,'history',[]);
while tNow < maxTime
    tNext = min(tNow+block,maxTime);
    [~,y,te,ye] = ode45(@(t,z) rhs(t,z,par),[tNow tNext],yNow,opts);
    check_feasibility(y.',par.p,'Case II trajectory from B');
    yNow = y(end,:).'; tNow = tNext;
    % Ignore any duplicate event reported at a block boundary.
    if ~isempty(times)
        keep = te>times(end)+1e-8;
        te = te(keep); ye = ye(keep,:);
    end
    times = [times; te(:)]; states = [states; ye]; %#ok<AGROW>
    if numel(times)>nReturns+1
        times = times(end-nReturns:end);
        states = states(end-nReturns:end,:);
    end
    if numel(times)>=nReturns+1
        err = abs(bsxfun(@minus,states(end-nReturns:end,:),seed.'));
        out.stateError = max(err(:));
        out.periodError = max(abs(diff(times(end-nReturns:end))-T));
    end
    out.integrationTime = tNow;
    out.history(end+1,:) = [tNow,out.stateError,out.periodError]; %#ok<AGROW>
    fprintf('Case II, B: t = %6.0f, section error = %.3e, period error = %.3e\n', ...
        tNow,out.stateError,out.periodError);
    if numel(times)>=nReturns+1 && times(end)>tNow-2*T && ...
            out.stateError<stateTol && out.periodError<periodTol
        out.converged = true;
        break;
    end
end
out.sectionTimes = times; out.sectionStates = states;
out.finalState = yNow;
end

function [value,isterminal,direction] = section_event(~,y,xSection)
value = y(5)-xSection;
isterminal = 0;
direction = 1;
end

function check_feasibility(Y,p,description)
% Y is 7-by-N. Small negative roundoff near boundaries is tolerated.
xR = Y(5,:); xF = Y(6,:);
S = [p*(1-xR)-Y(1,:); p*xR-Y(2,:); ...
    (1-p)*(1-xF)-Y(3,:); (1-p)*xF-Y(4,:)];
V = [Y(1:4,:); S; xR; xF; 1-xR; 1-xF; Y(7,:)];
assert(all(isfinite(Y(:))) && min(V(:))>=-1e-7, ...
    '%s left the biologically feasible state space.',description);
end

function eq = boundary_equilibrium_II(par)
% Payoff-improving rule: equilibrium with x_R = 1 and Delta_F = 0. No
% switching flow remains, so each compartment is at its no-switching steady state.
xF = fzero(@(v) boundary_residual(v,par),[0.15 0.40]);
[~,eq] = boundary_residual(xF,par);
assert(norm(rhs(0,eq,par),inf)<1e-10,'Boundary equilibrium failed the steady-state check.');
end

function [gap,eq] = boundary_residual(xF,par)
p = par.p; m = [p;1-p]; x = [1;xF];
Phi = m.'*x;
g = par.gamma; ss = par.sigma_s; si = par.sigma_i;
balance = @(q) par.beta*((1-Phi)/(g+q)+ss*si*Phi/(g+ss*q))-1;
q = fzero(balance,[0 par.beta]);
iN = m.*(1-x)*q/(g+q);
iA = m.*x*ss*q/(g+ss*q);
I = sum(iN+iA);
gap = par.CN-par.CA+(par.B0+par.BC*I)*(2*Phi-1);
eq = [iN(1);iA(1);iN(2);iA(2);x;I];
end

function [modulus,mu,phase] = leading_floquet(par,seed,T,opts,step)
% Monodromy matrix by central differences; drop the phase multiplier (= 1).
Mono = zeros(7);
for k = 1:7
    e = zeros(7,1); e(k) = step;
    a = ode45(@(t,y) rhs(t,y,par),[0 T],seed+e,opts);
    b = ode45(@(t,y) rhs(t,y,par),[0 T],seed-e,opts);
    Mono(:,k) = (a.y(:,end)-b.y(:,end))/(2*e(k));
end
mu = eig(Mono);
[~,ph] = min(abs(mu-1));
phase = mu(ph);
assert(abs(phase-1)<1e-4,'Could not identify the phase multiplier.');
mu(ph) = [];
modulus = max(abs(mu));
end

function Y = rk4_fixed(par,y0,tOut,h)
% Classical RK4 with step about h; returns states at tOut (7 x numel(tOut)).
Y = zeros(numel(y0),numel(tOut));
y = y0(:); Y(:,1) = y;
for k = 2:numel(tOut)
    n = max(1,ceil((tOut(k)-tOut(k-1))/h));
    dt = (tOut(k)-tOut(k-1))/n;
    t = tOut(k-1);
    for j = 1:n
        k1 = rhs(t,y,par);
        k2 = rhs(t+dt/2,y+dt/2*k1,par);
        k3 = rhs(t+dt/2,y+dt/2*k2,par);
        k4 = rhs(t+dt,y+dt*k3,par);
        y = y+dt/6*(k1+2*k2+2*k3+k4);
        t = t+dt;
    end
    Y(:,k) = y;
end
end

function fig = draw_figure(D)
    colI = [0 0 0];
    colII = [0.85 0.37 0.01];
    boundaryColor = [0.54 0.58 0.62];
    coverageColor = [0.63 0.66 0.70];
    fsTick = 8.5;
    fsLab = 10;
    fsTitle = 10.5;
    fsLeg = 8;

    fig = figure('Color','w','Units','centimeters','Position',[2 2 22 8.2]);

    % Match the PDF page to the figure canvas when using File > Save As.
    fig.PaperUnits = 'centimeters';
    pageSize = fig.Position(3:4);
    fig.PaperSize = pageSize;
    fig.PaperPosition = [0 0 pageSize];
    fig.PaperPositionMode = 'manual';

    layout = tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');

    % (a) Asymptotic equilibria and three repetitions of the validated orbit.
    % Both starts agree under Case I. They differ under Case II.
    axA = nexttile(layout,1);
    hold(axA,'on');
    T = D.period;
    t = [D.t D.t(2:end)+T D.t(2:end)+2*T];
    infection = [D.I D.I(2:end) D.I(2:end)];
    steadyI = yline(axA,sum(D.eqI(1:4)),'-','Color',colI,'LineWidth',1.1);
    steadyII = yline(axA,sum(D.eqII(1:4)),'--','Color',colII,'LineWidth',1.1);
    cycle = plot(axA,t,infection,'-','Color',colII,'LineWidth',1.2);
    style_axes(axA,[0 3*T],[0 0.25],'Time after transients','$I$',fsTick,fsLab);
    xticks(axA,0:20:100);
    yticks(axA,0:0.05:0.25);
    panel_title(axA,'$(a)$ Long-term infection dynamics',fsTitle);
    lgA = legend(axA,[steadyI steadyII cycle], ...
        {'Case I, from A and B','Case II, from A','Case II, from B'}, ...
        'Location','northeast','Orientation','vertical','Box','off','FontSize',fsLeg, ...
        'Interpreter','latex','AutoUpdate','off','NumColumns',1);
    lgA.ItemTokenSize = [18 12];

    % (b) Projection of the initial states and attractors onto (x_R,x_F).
    axB = nexttile(layout,2);
    hold(axB,'on');
    plot(axB,[0 1 1],[1 1 0],':','Color',boundaryColor,'LineWidth',0.8, ...
        'HandleVisibility','off');
    p = D.par.p;
    xR = linspace((D.coverage0-(1-p))/p,1,100);
    hEqual = plot(axB,xR,(D.coverage0-p*xR)/(1-p),':', ...
        'Color',coverageColor,'LineWidth',0.95);
    hCycle = plot(axB,[D.xR D.xR(1)],[D.xF D.xF(1)],'-','Color',colII,'LineWidth',1.2);
    hA = plot(axB,D.x0(1,1),D.x0(2,1),'o','MarkerSize',5, ...
        'MarkerEdgeColor',colI,'MarkerFaceColor','w','LineWidth',0.9);
    hB = plot(axB,D.x0(1,2),D.x0(2,2),'d','MarkerSize',5, ...
        'MarkerEdgeColor',colI,'MarkerFaceColor','w','LineWidth',0.9);
    hEqI = plot(axB,D.eqI(5),D.eqI(6),'s','MarkerSize',5.5, ...
        'MarkerEdgeColor','w','MarkerFaceColor',colI);
    hEqII = plot(axB,D.eqII(5),D.eqII(6),'o','MarkerSize',5.5, ...
        'MarkerEdgeColor','w','MarkerFaceColor',colII);

    style_axes(axB,[-0.025 1.05],[-0.025 1.05],'$x_R$','$x_F$',fsTick,fsLab);
    xticks(axB,0:0.25:1);
    yticks(axB,0:0.25:1);
    panel_title(axB,'$(b)$ Initial states and long-term behavior',fsTitle);
    coverageLabel = sprintf('Equal $\\Phi(0)=%.2f$',D.coverage0);
    lgB = legend(axB,[hA hB hEqual hEqI hEqII hCycle], ...
        {'Initial state A','Initial state B',coverageLabel, ...
         'Case I equilibrium (A and B)','Case II equilibrium (from A)', ...
         'Case II cycle (from B)'}, ...
        'Location','southwest','Orientation','vertical','Box','off','FontSize',fsLeg, ...
        'Interpreter','latex','AutoUpdate','off','NumColumns',2);
    lgB.ItemTokenSize = [18 12];

    drawnow;
    for k = [300 1100]
        add_arrow_head(axB,[D.xR(k);D.xF(k)],[D.xR(k+6);D.xF(k+6)],colII);
    end
end

function add_arrow_head(ax,p,q,col)
% Filled triangle at p pointing towards q, drawn in physical units so its
% shape is not distorted by unequal axis scaling.
old = ax.Units; ax.Units = 'centimeters'; pos = ax.InnerPosition; ax.Units = old;
xl = xlim(ax); yl = ylim(ax);
sx = pos(3)/diff(xl); sy = pos(4)/diff(yl);
d = [(q(1)-p(1))*sx, (q(2)-p(2))*sy]; d = d/norm(d);
nrm = [-d(2) d(1)];
L = 0.22; W = 0.09;                                % cm
tip = [p(1)*sx p(2)*sy]+0.5*L*d;
base = tip-L*d;
v = [tip; base+W*nrm; base-W*nrm];
patch(ax,v(:,1)/sx,v(:,2)/sy,col,'EdgeColor','none','HandleVisibility','off');
end

function style_axes(ax,xl,yl,xlab,ylab,fsTick,fsLab)
xlim(ax,xl); ylim(ax,yl);
xlabel(ax,xlab,'Interpreter','latex','FontSize',fsLab);
ylabel(ax,ylab,'Interpreter','latex','FontSize',fsLab);
set(ax,'FontName','Times New Roman','FontSize',fsTick,'TickLabelInterpreter','latex', ...
    'Box','on','LineWidth',0.8,'TickDir','in','Layer','top');
end

function panel_title(ax,str,fs)
title(ax,str,'Interpreter','latex','FontWeight','normal','FontSize',fs);
ax.TitleHorizontalAlignment = 'center';
end
