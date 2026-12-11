function Calculate_Periodic_Orbits_Fig2_5
% MatCont continuation of periodic orbits for Figs. 2-5.
% Stage 1: continuation from stability-changing Hopf points.
% Stage 2: continuation from simulated cycles near candidate boundary-cycle bifurcations.
%
% Input: generated_figures/alpha_p/equilibrium_data.mat (Plot_Fig2_5).
% Output: periodic-orbit envelopes and bifurcation CSV files in source_data/.
% Requires MatCont 7.6 on the MATLAB path.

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

opt0 = contset;
opt0 = contset(opt0,'Singularities',1);
opt0 = contset(opt0,'Multipliers',1);
opt0 = contset(opt0,'Adapt',1);
opt0 = contset(opt0,'MaxNumPoints',chunkPoints);
opt0 = contset(opt0,'InitStepsize',2e-5);
opt0 = contset(opt0,'MinStepsize',1e-9);
opt0 = contset(opt0,'MaxStepsize',5e-3);
opt0 = contset(opt0,'FunTolerance',1e-7);
opt0 = contset(opt0,'VarTolerance',1e-7);

% Reuse saved Stage 1 branches when available.
reuseStage1 = true;

cycles = repmat(cycle_template(),0,1);
if reuseStage1 && isfile(cycleFile)
    old = load(cycleFile,'envelopeResults');
    cycles = normalize_cycles(old.envelopeResults.cycles(:));
    cycles = cycles(~contains({cycles.event},'_BP'));   % Exclude previously saved Stage 2 branches.
    fprintf('Reusing %d Stage 1 branches from %s\n',numel(cycles),cycleFile);
    panelsStage1 = [];
else
    panelsStage1 = 1:4;
end

%% Stage 1: Continuation from stability-changing Hopf points
for panel = panelsStage1
    d = results.datasets{panel};
    p = d.parameters;
    for i = 1:numel(d.events)
        e = d.events(i);
        if ~e.stability_changing, continue; end

        P = parameter_vector(e.beta,p);
        fprintf('\nPanel %d, %s: beta_H = %.10f\n',panel,e.name,e.beta);

        for direction = 1:2
            clear global cds lds eds hds
            [x0,v0] = init_H_LC(@matcont_system,e.y,P,1,amplitude,ntst,ncol);
            c = continue_branch(x0,v0,direction,panel,e.name,e.beta, ...
                d.events,p,opt0,chunkPoints,maxChunks);

            if numel(c.beta) >= 10
                cycles(end+1,1) = c; %#ok<AGROW>
                write_cycle_csv(c,sourceDir);
            end
        end
    end
end

%% Stage 2: Continuation of mixed-behavior cycles
dBeta = 5e-3;   % Offset from the candidate event.
nStage1 = numel(cycles);
done = zeros(0,2);   % Previously processed [panel, beta] pairs.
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
        for s = [1 -1]
            betaS = sp.beta+s*dBeta;
            [tt,yy,ok] = simulate_off_boundary(e.y,betaS,p,classIdx,side);
            if ~ok, continue; end
            found = true;
            name = sprintf('%s_BP%d',c0.event,size(done,1));
            fprintf('  Mixed-behavior cycle found at beta = %.5f (%s)\n',betaS,name);
            for direction = 1:2
                clear global cds lds eds hds
                [x0,v0] = initOrbLC(@matcont_system,tt,yy, ...
                    parameter_vector(betaS,p),1,ntst,ncol,1e-2);
                c = continue_branch(x0,v0,direction,c0.panel,name,NaN, ...
                    d.events,p,opt0,chunkPoints,maxChunks);
                if numel(c.beta) >= 10
                    cycles(end+1,1) = c; 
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

%% Continuation and orbit initialization

function P = parameter_vector(beta,p)
P = [beta,p.gamma,p.sigma_s,p.sigma_i,p.p, ...
    p.kR,p.kF,p.CI,p.CA,p.CN,p.BC,p.alpha];
end

function c = continue_branch(x0,v0,direction,panel,name,betaStart, ...
    events,p,opt0,chunkPoints,maxChunks)
% betaStart is NaN for branches initialized from simulated orbits.
c = cycle_template();
c.panel = panel;
c.event = name;
c.direction = direction;
source = struct('name',name);
for block = 1:maxChunks
    opt = contset(opt0,'Backward',double(direction==2 && block==1));
    [xlc,vlc,slc,~,flc] = cont(@limitcycle,x0,v0,opt);
    n = size(xlc,2);
    if n < 2, break; end

    % Stop near another stability-changing Hopf point.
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
% Match saved branches to the current structure.
out = repmat(cycle_template(),numel(in),1);
names = fieldnames(cycle_template());
for k = 1:numel(in)
    for f = 1:numel(names)
        if isfield(in(k),names{f})
            out(k).(names{f}) = in(k).(names{f});
        end
    end
    % Legacy stability field.
    if ~isfield(in(k),'stable') && isfield(in(k),'stabilityCertified')
        out(k).stable = in(k).stabilityCertified;
    end
    if ~isfield(in(k),'stabilityReliable')
        out(k).stabilityReliable = true(size(out(k).beta));
    end
end
end

function [onBoundary,classIdx,side] = boundary_class(c)
% classIdx = 5 (x_R) or 6 (x_F); side = 0 or 1.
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
% Perturb the boundary equilibrium and integrate to initialize a mixed-behavior cycle.
% Return 1.5 estimated periods for initOrbLC.
push = 1e-3;
y0 = y0(:);
y0(classIdx) = side*(1-push)+(1-side)*push;
y0(7) = 1.01*y0(7);   % Perturb perceived risk.
Pc = num2cell(parameter_vector(beta,p));
opts = odeset('RelTol',1e-9,'AbsTol',1e-11,'MaxStep',1);
T = 8000;
[t,y] = ode15s(@(t,y) mc_fun(t,y,Pc{:}),[0 T],y0,opts);
tail = t > T-1500;
I = sum(y(tail,1:4),2);
x = y(tail,classIdx);
distance = side*(1-x)+(1-side)*x;
ok = (max(I)-min(I) > 1e-4) && (max(distance) > 1e-5);
tt = []; yy = [];
if ~ok, return; end
% Estimate the period from successive upper-half infection peaks.
upper = I > min(I)+0.5*(max(I)-min(I));
locs = find(I(2:end-1)>I(1:end-2) & I(2:end-1)>=I(3:end) & upper(2:end-1))+1;
tTail = t(tail);
if numel(locs) < 4, ok = false; return; end
period = mean(diff(tTail(locs)));
% Sample 1.5 periods on a uniform grid.
t0 = tTail(locs(end-3));
tt = linspace(0,1.5*period,1500)';
yy = interp1(t,y,t0+tt,'pchip');
fprintf('  Simulated cycle: period = %.3f, I in [%.4f, %.4f]\n', ...
    period,min(I),max(I));
end

%% Feasibility and Floquet stability

function ok = feasible_orbit(U,p)
% U contains the seven state variables at the collocation mesh points.
tol = 1e-7;
S = [p.p*(1-U(5,:))-U(1,:), p.p*U(5,:)-U(2,:), ...
     (1-p.p)*(1-U(6,:))-U(3,:), (1-p.p)*U(6,:)-U(4,:)];
ok = min(U,[],'all')>=-tol && max(U(5:7,:),[],'all')<=1+tol && min(S)>=-tol;
end

function [mu,trivialDistance] = nontrivial_multipliers(mu)
% Remove the multiplier closest to +1.
[trivialDistance,idx] = min(abs(mu-1));
mu(idx) = [];
end

function c = append_chunk(c,xlc,flc,p)
global lds
tps = lds.tps;
for j = 1:size(xlc,2)
    beta = xlc(end,j);
    if beta<0 || beta>2, continue; end
    U = reshape(xlc(1:7*tps,j),7,tps);
    if ~feasible_orbit(U,p), continue; end

    [mu,trivialDistance] = nontrivial_multipliers(flc(end-6:end,j));
    muMax = max(abs(mu));
    reliable = trivialDistance < 1e-3;   % Tolerance for the phase multiplier.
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

%% Periodic-orbit events and stopping criteria

function c = append_special_points(c,xlc,slc,flc,betaH)
% Check MatCont LPC and NS labels; classify NS candidates by the multiplier spectrum.
% Real multipliers near +1 are recorded as Real+1.
global lds
for j = 1:numel(slc)
    type = strtrim(slc(j).label);
    if ~any(strcmp(type,{'LPC','NS'})), continue; end
    idx = slc(j).index;
    beta = xlc(end,idx);
    U = reshape(xlc(1:7*lds.tps,idx),7,lds.tps);
    I = sum(U(1:4,:),1);
    % Exclude negligible-amplitude events near the initial Hopf point.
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
% Find the first point near another stability-changing Hopf point
% using beta and period tolerances; return 0 if none is found.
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
global lds
beta = xlc(end,end);
U = reshape(xlc(1:7*lds.tps,end),7,lds.tps);
yes = beta<-.01 || beta>2.01 || ~feasible_orbit(U,p);
end

%% Data export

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
        panel(end+1,1) = c.panel;           
        event{end+1,1} = c.event;           
        direction(end+1,1) = c.direction;   
        type{end+1,1} = sp.type;            
        beta(end+1,1) = sp.beta;            
        period(end+1,1) = sp.period;        
        Imin(end+1,1) = sp.Imin;           
        Imax(end+1,1) = sp.Imax;            
    end
end
T = table(panel,event,direction,type,beta,period,Imin,Imax);
writetable(T,fullfile(folder,'alpha_p_cycle_bifurcations.csv'));
end

%% MatCont system

function out = matcont_system
out = cell(1,9);
out{1} = @mc_init;
out{2} = @mc_fun;
out{3} = @mc_jacobian;
out{4} = @mc_jacobianp;
end

function [tspan,y0,options] = mc_init
tspan = [0 100]; y0 = zeros(7,1); options = odeset;
end

function dy = mc_fun(~,y,beta,gamma,sigma_s,sigma_i,p,kR,kF,CI,CA,CN,BC,alpha)
% Reduced seven-dimensional system under bidirectional switching (B0 = 0).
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
% State Jacobian by centered finite differences.
J = zeros(7);
for j = 1:7
    h = 1e-6*max(1,abs(y(j)));
    yp = y; ym = y;
    yp(j) = yp(j)+h; ym(j) = ym(j)-h;
    J(:,j) = (mc_fun(t,yp,varargin{:})-mc_fun(t,ym,varargin{:}))/(2*h);
end
end

function Jp = mc_jacobianp(~,y,~,~,sigma_s,sigma_i,p,varargin)
% Parameter Jacobian: beta is the active parameter.
nr = y(1); ar = y(2); nf = y(3); af = y(4); xR = y(5); xF = y(6);
Lambda = nr+nf+sigma_i*(ar+af);
Jp = zeros(7,12);
Jp(:,1) = [Lambda*(p*(1-xR)-nr); sigma_s*Lambda*(p*xR-ar); ...
           Lambda*((1-p)*(1-xF)-nf); sigma_s*Lambda*((1-p)*xF-af); 0; 0; 0];
end
