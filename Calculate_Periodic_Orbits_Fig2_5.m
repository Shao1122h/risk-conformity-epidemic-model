function Calculate_Periodic_Orbits_Fig2_5
% Periodic orbits for Figures 2-5, continued with MatCont from the
% stability-changing Hopf points found by Plot_Fig2_5.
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

cycles = repmat(cycle_template(),0,1);

%% Continue periodic orbits from each stability-changing Hopf point
for panel = 1:4
    d = results.datasets{panel};
    p = d.parameters;
    for i = 1:numel(d.events)
        e = d.events(i);
        if ~e.stability_changing, continue; end       % true only for Hopf points

        P = [e.beta,p.gamma,p.sigma_s,p.sigma_i,p.p, ...
            p.kR,p.kF,p.CI,p.CA,p.CN,p.BC,p.alpha];
        fprintf('\nPanel %d, %s: beta_H = %.10f\n',panel,e.name,e.beta);

        % Continue in both directions: some branches grow in only one.
        for direction = 1:2
            clear global cds lds eds hds
            [x0,v0] = init_H_LC(@matcont_system,e.y,P,1,amplitude,ntst,ncol);

            c = cycle_template();
            c.panel = panel;
            c.event = e.name;
            c.direction = direction;

            for block = 1:maxChunks
                opt = contset(opt0,'Backward',double(direction==2 && block==1));
                [xlc,vlc,slc,~,flc] = cont(@limitcycle,x0,v0,opt);
                n = size(xlc,2);
                if n < 2, break; end            % no progress in this direction

                % Stop on reaching another stability-changing Hopf point
                hit = target_hopf_index(xlc,d.events,e);
                if hit > 0
                    xlc = xlc(:,1:hit);
                    flc = flc(:,1:hit);
                    slc = slc([slc.index]<=hit);
                end
                c = append_chunk(c,xlc,flc,p);
                c = append_special_points(c,xlc,slc,flc,e.beta);
                fprintf('  Direction %d, block %d: %d points, beta = %.8f\n', ...
                    direction,block,n,xlc(end,end));

                if hit>0 || reached_endpoint(xlc,p) || n<chunkPoints, break; end
                x0 = xlc(:,end);
                v0 = vlc(:,end);
            end

            % Keep only branches with a meaningful number of feasible points
            if numel(c.beta) >= 10
                cycles(end+1,1) = c; %#ok<AGROW>
                write_cycle_csv(c,sourceDir);
            end
        end
    end
end

envelopeResults = struct('cycles',cycles);
save(cycleFile,'envelopeResults','-v7.3');
write_special_csv(cycles,sourceDir);
fprintf('\nSaved periodic-orbit data to %s\n',cycleFile);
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
