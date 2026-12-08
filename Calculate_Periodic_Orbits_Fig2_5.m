function Calculate_Periodic_Orbits_Fig2_5
% Periodic orbits for Figures 2-5, continued with MatCont from the
% stability-changing Hopf points found by Plot_Fig2_5.
%
% Stage 1: continue cycles from each stability-changing Hopf point.
% Stage 2: branch switching. A cycle born on a behavioral boundary
%   (e.g. x_R = 1) can lose stability when a real Floquet multiplier
%   crosses +1 ('Real+1'). There a branch of cycles with both classes
%   mixed bifurcates off the boundary (transcritical bifurcation of
%   cycles). MatCont does not switch to that branch, so we start it by
%   simulation from a state pushed slightly off the boundary, take one
%   period of the resulting orbit with initOrbLC and continue it in
%   both directions.
%
% Input : generated_figures/alpha_p/equilibrium_data.mat  (from Plot_Fig2_5)
% Output: source_data/alpha_p_matcont_envelopes.mat
%         source_data/alpha_p_envelope_panel_*_dir*.csv
%         source_data/alpha_p_cycle_bifurcations.csv
% MatCont 7.6 must be on the MATLAB path.

%% Files and numerical settings
rootDir = fileparts(mfilename('fullpath'));
sourceDir = fullfile(rootDir,'source_data');
eqFile = fullfile(rootDir,'generated_figures','alpha_p','equilibrium_data.mat');
cycleFile = fullfile(sourceDir,'alpha_p_matcont_envelopes.mat');
S = load(eqFile,'results');
results = S.results;

ntst = 40;            % mesh intervals
ncol = 4;             % collocation points per interval
amplitude = 2e-5;     % initial amplitude at the Hopf point
chunkPoints = 500;    % continuation points per block
maxChunks = 10;       % maximum number of blocks per direction

% Continuation options shared by all runs ('Backward' is set per block)
opt0 = contset;
opt0 = contset(opt0,'Singularities',1);    % detect LPC and NS points
opt0 = contset(opt0,'Multipliers',1);      % compute Floquet multipliers
opt0 = contset(opt0,'Adapt',1);            % mesh adaptation
opt0 = contset(opt0,'MaxNumPoints',chunkPoints);
opt0 = contset(opt0,'InitStepsize',2e-5);
opt0 = contset(opt0,'MinStepsize',1e-9);
opt0 = contset(opt0,'MaxStepsize',5e-3);
opt0 = contset(opt0,'FunTolerance',1e-7);
opt0 = contset(opt0,'VarTolerance',1e-7);

% Stage 1 takes long. With reuseStage1 = true, the Hopf branches already
% saved in cycleFile are reused and only Stage 2 is computed.
reuseStage1 = true;

cycles = repmat(cycle_template(),0,1);
if reuseStage1 && isfile(cycleFile)
    old = load(cycleFile,'envelopeResults');
    cycles = normalize_cycles(old.envelopeResults.cycles(:));
    cycles = cycles(~contains({cycles.event},'_BP'));   % drop old Stage 2 branches
    fprintf('Reusing %d Stage 1 branches from %s\n',numel(cycles),cycleFile);
    panelsStage1 = [];
else
    panelsStage1 = 1:4;
end

%% Stage 1: continue periodic orbits from each stability-changing Hopf point
for panel = panelsStage1
    d = results.datasets{panel};
    p = d.parameters;
    for i = 1:numel(d.events)
        e = d.events(i);
        if ~e.stability_changing, continue; end       % true only for Hopf points

        P = parameter_vector(e.beta,p);
        fprintf('\nPanel %d, %s: beta_H = %.10f\n',panel,e.name,e.beta);

        % Continue in both directions: some branches grow in only one.
        for direction = 1:2
            clear global cds lds eds hds
            [x0,v0] = init_H_LC(@matcont_system,e.y,P,1,amplitude,ntst,ncol);
            c = continue_branch(x0,v0,direction,panel,e.name,e.beta, ...
                d.events,p,opt0,chunkPoints,maxChunks);

            % Keep only branches with a meaningful number of feasible points
            if numel(c.beta) >= 10
                cycles(end+1,1) = c; %#ok<AGROW>
                write_cycle_csv(c,sourceDir);
            end
        end
    end
end

%% Stage 2: switch to mixed-behavior cycles at 'Real+1' points of boundary cycles
dBeta = 5e-3;        % distance from the branch point at which to simulate
nStage1 = numel(cycles);
done = zeros(0,2);   % [panel, beta] of branch points already handled
for k = 1:nStage1
    c0 = cycles(k);
    [onBoundary,classIdx,side] = boundary_class(c0);
    if ~onBoundary, continue; end
    d = results.datasets{c0.panel};
    p = d.parameters;
    e = d.events(strcmp({d.events.name},c0.event));
    for sp = c0.special
        if ~strcmp(sp.type,'Real+1'), continue; end
        if any(done(:,1)==c0.panel & abs(done(:,2)-sp.beta)<1e-4), continue; end
        done(end+1,:) = [c0.panel sp.beta]; %#ok<AGROW>
        fprintf('\nPanel %d, %s: Real+1 at beta = %.8f, switching branch\n', ...
            c0.panel,c0.event,sp.beta);

        found = false;
        for s = [1 -1]                         % try just above, then just below
            betaS = sp.beta+s*dBeta;
            [tt,yy,ok] = simulate_off_boundary(e.y,betaS,p,classIdx,side);
            if ~ok, continue; end
            found = true;
            name = sprintf('%s_BP%d',c0.event,size(done,1));
            fprintf('  Mixed-behavior cycle found at beta = %.5f (%s)\n',betaS,name);
            for direction = 1:2
                clear global cds lds eds hds
                % MatCont's initializer from a simulated orbit
                [x0,v0] = initOrbLC(@matcont_system,tt,yy, ...
                    parameter_vector(betaS,p),1,ntst,ncol,1e-2);
                c = continue_branch(x0,v0,direction,c0.panel,name,NaN, ...
                    d.events,p,opt0,chunkPoints,maxChunks);
                if numel(c.beta) >= 10
                    cycles(end+1,1) = c; %#ok<AGROW>
                    write_cycle_csv(c,sourceDir);
                end
            end
            break
        end
        if ~found
            fprintf('  No mixed-behavior cycle found near this point.\n');
        end
    end
end

envelopeResults = struct('cycles',cycles);
save(cycleFile,'envelopeResults','-v7.3');
write_special_csv(cycles,sourceDir);
fprintf('\nSaved periodic-orbit data to %s\n',cycleFile);
end

%% ========================================================================
%  Continuation of one branch and branch switching (Stage 2)
%  ========================================================================

function P = parameter_vector(beta,p)
P = [beta,p.gamma,p.sigma_s,p.sigma_i,p.p, ...
    p.kR,p.kF,p.CI,p.CA,p.CN,p.BC,p.alpha];
end

function c = continue_branch(x0,v0,direction,panel,name,betaStart, ...
    events,p,opt0,chunkPoints,maxChunks)
% Continue a cycle branch in one direction, in blocks of chunkPoints.
% betaStart is the Hopf value (NaN when the branch starts from an orbit).
c = cycle_template();
c.panel = panel;
c.event = name;
c.direction = direction;
source = struct('name',name);
for block = 1:maxChunks
    opt = contset(opt0,'Backward',double(direction==2 && block==1));
    [xlc,vlc,slc,~,flc] = cont(@limitcycle,x0,v0,opt);
    n = size(xlc,2);
    if n < 2, break; end                    % no progress in this direction

    % Stop on reaching a stability-changing Hopf point
    hit = target_hopf_index(xlc,events,source);
    if hit > 0
        xlc = xlc(:,1:hit);
        flc = flc(:,1:hit);
        slc = slc([slc.index]<=hit);
    end
    c = append_chunk(c,xlc,flc,p);
    c = append_special_points(c,xlc,slc,flc,betaStart);
    fprintf('  %s, direction %d, block %d: %d points, beta = %.8f\n', ...
        name,direction,block,n,xlc(end,end));

    if hit>0 || reached_endpoint(xlc,p) || n<chunkPoints, break; end
    x0 = xlc(:,end);
    v0 = vlc(:,end);
end
end

function out = normalize_cycles(in)
% Copy branches saved by an earlier version of this script into the
% current cycle_template, so that new branches can be appended to them.
out = repmat(cycle_template(),numel(in),1);
names = fieldnames(cycle_template());
for k = 1:numel(in)
    for f = 1:numel(names)
        if isfield(in(k),names{f})
            out(k).(names{f}) = in(k).(names{f});
        end
    end
    % Older files called the stability flag 'stabilityCertified'
    if ~isfield(in(k),'stable') && isfield(in(k),'stabilityCertified')
        out(k).stable = in(k).stabilityCertified;
    end
    if ~isfield(in(k),'stabilityReliable')
        out(k).stabilityReliable = true(size(out(k).beta));
    end
end
end

function [onBoundary,classIdx,side] = boundary_class(c)
% Is this whole branch of cycles on a behavioral boundary?
% classIdx = 5 (x_R) or 6 (x_F); side = 1 (fraction = 1) or 0 (fraction = 0).
tol = 1e-6;
onBoundary = false; classIdx = []; side = [];
if isempty(c.beta), return; end
if all(c.xRmin>1-tol),     onBoundary = true; classIdx = 5; side = 1;
elseif all(c.xRmax<tol),   onBoundary = true; classIdx = 5; side = 0;
elseif all(c.xFmin>1-tol), onBoundary = true; classIdx = 6; side = 1;
elseif all(c.xFmax<tol),   onBoundary = true; classIdx = 6; side = 0;
end
end

function [tt,yy,ok] = simulate_off_boundary(y0,beta,p,classIdx,side)
% Start from the boundary equilibrium y0, push the boundary class slightly
% into the interior, simulate, and test whether the attractor is a cycle
% on which that class stays mixed. Returns about 1.5 periods of the orbit
% (tt column vector, yy rows = time points) for initOrbLC, which needs an
% orbit longer than one period but shorter than two.
push = 1e-3;
y0 = y0(:);
y0(classIdx) = side*(1-push)+(1-side)*push;
y0(7) = 1.01*y0(7);                         % small kick off equilibrium
Pc = num2cell(parameter_vector(beta,p));
opts = odeset('RelTol',1e-9,'AbsTol',1e-11,'MaxStep',1);
T = 8000;
[t,y] = ode15s(@(t,y) mc_fun(t,y,Pc{:}),[0 T],y0,opts);
tail = t > T-1500;
I = sum(y(tail,1:4),2);
x = y(tail,classIdx);
distance = side*(1-x)+(1-side)*x;           % distance from the boundary
ok = (max(I)-min(I) > 1e-4) && (max(distance) > 1e-5);
tt = []; yy = [];
if ~ok, return; end
% Period from successive maxima of I in the upper half of its range
upper = I > min(I)+0.5*(max(I)-min(I));
locs = find(I(2:end-1)>I(1:end-2) & I(2:end-1)>=I(3:end) & upper(2:end-1))+1;
tTail = t(tail);
if numel(locs) < 4, ok = false; return; end
period = mean(diff(tTail(locs)));
% 1.5 periods starting at a late maximum, on a uniform time grid
t0 = tTail(locs(end-3));
tt = linspace(0,1.5*period,1500)';
yy = interp1(t,y,t0+tt,'pchip');
fprintf('  Simulated cycle: period = %.3f, I in [%.4f, %.4f]\n', ...
    period,min(I),max(I));
end

%% ========================================================================
%  Feasibility and Floquet stability
%  ========================================================================

function ok = feasible_orbit(U,p)
% U: 7 x tps states on the collocation mesh. Feasible if all states and
% reconstructed susceptible fractions are nonnegative and x_R, x_F, M <= 1.
tol = 1e-7;
S = [p.p*(1-U(5,:))-U(1,:), p.p*U(5,:)-U(2,:), ...
     (1-p.p)*(1-U(6,:))-U(3,:), (1-p.p)*U(6,:)-U(4,:)];
ok = min(U,[],'all')>=-tol && max(U(5:7,:),[],'all')<=1+tol && min(S)>=-tol;
end

function [mu,trivialDistance] = nontrivial_multipliers(mu)
% Remove the trivial Floquet multiplier (the one closest to +1).
[trivialDistance,idx] = min(abs(mu-1));
mu(idx) = [];
end

function c = append_chunk(c,xlc,flc,p)
% Store feasible orbits with beta in [0,2] and their Floquet stability.
global lds
tps = lds.tps;
for j = 1:size(xlc,2)
    beta = xlc(end,j);
    if beta<0 || beta>2, continue; end
    U = reshape(xlc(1:7*tps,j),7,tps);
    if ~feasible_orbit(U,p), continue; end

    [mu,trivialDistance] = nontrivial_multipliers(flc(end-6:end,j));
    muMax = max(abs(mu));
    reliable = trivialDistance < 1e-3;      % trivial multiplier resolved
    I = sum(U(1:4,:),1);
    Phi = p.p*U(5,:)+(1-p.p)*U(6,:);

    c.beta(end+1) = beta;
    c.period(end+1) = xlc(end-1,j);
    c.xRmin(end+1) = min(U(5,:));   c.xRmax(end+1) = max(U(5,:));
    c.xFmin(end+1) = min(U(6,:));   c.xFmax(end+1) = max(U(6,:));
    c.Imin(end+1) = min(I);         c.Imax(end+1) = max(I);
    c.Phimin(end+1) = min(Phi);     c.Phimax(end+1) = max(Phi);
    c.maxMultiplier(end+1) = muMax;
    c.stabilityReliable(end+1) = reliable;
    c.stable(end+1) = reliable && muMax<1+1e-6;
end
end

%% ========================================================================
%  Periodic-orbit bifurcations and stopping criteria
%  ========================================================================

function c = append_special_points(c,xlc,slc,flc,betaH)
% Limit points of cycles (LPC) and Neimark-Sacker points (NS) detected by
% MatCont. NS labels are kept only for complex multipliers on the unit
% circle; a real multiplier near +1 is relabeled 'Real+1'.
global lds
for j = 1:numel(slc)
    type = strtrim(slc(j).label);
    if ~any(strcmp(type,{'LPC','NS'})), continue; end
    idx = slc(j).index;
    beta = xlc(end,idx);
    U = reshape(xlc(1:7*lds.tps,idx),7,lds.tps);
    I = sum(U(1:4,:),1);
    % Skip records at the initial Hopf point (negligible amplitude)
    if abs(beta-betaH)<1e-5 && max(I)-min(I)<1e-4, continue; end
    if strcmp(type,'NS')
        mu = nontrivial_multipliers(flc(end-6:end,idx));
        if any(abs(imag(mu))>1e-5 & abs(abs(mu)-1)<1e-3)
            type = 'NS';
        elseif any(abs(imag(mu))<1e-5 & abs(mu-1)<1e-3)
            type = 'Real+1';
        else
            continue
        end
    end
    if all(abs([c.special.beta]-beta) > 1e-8)
        c.special(end+1) = struct('type',type,'beta',beta, ...
            'period',xlc(end-1,idx),'Imin',min(I),'Imax',max(I));
    end
end
end

function hit = target_hopf_index(xlc,events,source)
% First continuation point at another stability-changing Hopf point
% (same beta and period); 0 if none is reached.
hit = 0;
for j = 1:numel(events)
    e = events(j);
    if ~e.stability_changing || strcmp(e.name,source.name), continue; end
    T = 2*pi/e.omega;
    idx = find(abs(xlc(end,:)-e.beta)<5e-5 & abs(xlc(end-1,:)-T)/T<5e-3,1);
    if ~isempty(idx) && (hit==0 || idx<hit), hit = idx; end
end
end

function yes = reached_endpoint(xlc,p)
% Stop when the last orbit leaves the beta range or becomes infeasible.
global lds
beta = xlc(end,end);
U = reshape(xlc(1:7*lds.tps,end),7,lds.tps);
yes = beta<-.01 || beta>2.01 || ~feasible_orbit(U,p);
end

%% ========================================================================
%  Data format and CSV files
%  ========================================================================

function c = cycle_template()
c = struct('panel',[],'event','','direction',[],'beta',[],'period',[], ...
    'xRmin',[],'xRmax',[],'xFmin',[],'xFmax',[], ...
    'Imin',[],'Imax',[],'Phimin',[],'Phimax',[], ...
    'maxMultiplier',[],'stabilityReliable',[],'stable',[], ...
    'special',struct('type',{},'beta',{},'period',{},'Imin',{},'Imax',{}));
end

function write_cycle_csv(c,folder)
names = {'beta','period','xRmin','xRmax','xFmin','xFmax','Imin','Imax', ...
    'Phimin','Phimax','maxMultiplier','stabilityReliable','stable'};
T = table();
for k = 1:numel(names)
    T.(names{k}) = c.(names{k})(:);
end
writetable(T,fullfile(folder, ...
    sprintf('alpha_p_envelope_panel_%d_%s_dir%d.csv',c.panel,c.event,c.direction)));
end

function write_special_csv(cycles,folder)
panel = []; event = {}; direction = []; type = {};
beta = []; period = []; Imin = []; Imax = [];
for i = 1:numel(cycles)
    c = cycles(i);
    for sp = c.special
        panel(end+1,1) = c.panel;           %#ok<AGROW>
        event{end+1,1} = c.event;           %#ok<AGROW>
        direction(end+1,1) = c.direction;   %#ok<AGROW>
        type{end+1,1} = sp.type;            %#ok<AGROW>
        beta(end+1,1) = sp.beta;            %#ok<AGROW>
        period(end+1,1) = sp.period;        %#ok<AGROW>
        Imin(end+1,1) = sp.Imin;            %#ok<AGROW>
        Imax(end+1,1) = sp.Imax;            %#ok<AGROW>
    end
end
T = table(panel,event,direction,type,beta,period,Imin,Imax);
writetable(T,fullfile(folder,'alpha_p_cycle_bifurcations.csv'));
end

%% ========================================================================
%  MatCont system: 7 state variables, 12 parameters (beta is parameter 1)
%  ========================================================================

function out = matcont_system
% MatCont system-file format: {init, rhs, jacobian, jacobianp, ...}
out = cell(1,9);
out{1} = @mc_init;
out{2} = @mc_fun;
out{3} = @mc_jacobian;
out{4} = @mc_jacobianp;
end

function [tspan,y0,options] = mc_init
% Required by the MatCont system-file format; not used in continuation.
tspan = [0 100]; y0 = zeros(7,1); options = odeset;
end

function dy = mc_fun(~,y,beta,gamma,sigma_s,sigma_i,p,kR,kF,CI,CA,CN,BC,alpha)
% Seven-dimensional reduced system (Eq. 18), same as rhs in Plot_Fig2_5.
nr = y(1); ar = y(2); nf = y(3); af = y(4); xR = y(5); xF = y(6); M = y(7);
Lambda = nr+nf+sigma_i*(ar+af);
I = nr+ar+nf+af;
Phi = p*xR+(1-p)*xF;
K = CI*(1-sigma_s);
H = 1-(1-sigma_i)*Phi;
uR = kR*xR*(CN+K*M*H);
vR = kR*(1-xR)*CA;
uF = kF*xF*(CN+BC*M*Phi);
vF = kF*(1-xF)*(CA+BC*M*(1-Phi));
SnR = p*(1-xR)-nr;      SaR = p*xR-ar;
SnF = (1-p)*(1-xF)-nf;  SaF = (1-p)*xF-af;
dy = [beta*Lambda*SnR-gamma*nr-uR*nr+vR*ar; ...
      beta*sigma_s*Lambda*SaR-gamma*ar+uR*nr-vR*ar; ...
      beta*Lambda*SnF-gamma*nf-uF*nf+vF*af; ...
      beta*sigma_s*Lambda*SaF-gamma*af+uF*nf-vF*af; ...
      kR*xR*(1-xR)*(CN-CA+K*M*H); ...
      kF*xF*(1-xF)*(CN-CA+BC*M*(2*Phi-1)); ...
      alpha*(I-M)];
end

function J = mc_jacobian(t,y,varargin)
% State Jacobian by centered finite differences (same step as Plot_Fig2_5).
J = zeros(7);
for j = 1:7
    h = 1e-6*max(1,abs(y(j)));
    yp = y; ym = y;
    yp(j) = yp(j)+h; ym(j) = ym(j)-h;
    J(:,j) = (mc_fun(t,yp,varargin{:})-mc_fun(t,ym,varargin{:}))/(2*h);
end
end

function Jp = mc_jacobianp(~,y,~,~,sigma_s,sigma_i,p,varargin)
% Parameter Jacobian; only the column for beta (parameter 1) is needed.
nr = y(1); ar = y(2); nf = y(3); af = y(4); xR = y(5); xF = y(6);
Lambda = nr+nf+sigma_i*(ar+af);
Jp = zeros(7,12);
Jp(:,1) = [Lambda*(p*(1-xR)-nr); sigma_s*Lambda*(p*xR-ar); ...
           Lambda*((1-p)*(1-xF)-nf); sigma_s*Lambda*((1-p)*xF-af); 0; 0; 0];
end
