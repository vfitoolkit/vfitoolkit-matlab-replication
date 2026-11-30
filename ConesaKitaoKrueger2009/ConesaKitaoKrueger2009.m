% Replication of Conesa, Kitao & Krueger (2009) - Taxing Capital? Not a Bad Idea After All
% Comment: the number of grid points being used here is overly large, this is because it is a replication.

% One decision variable: labor supply (l)
% One endogenous state variable: assets (a)
% One stochastic exogenous state variable (z, which represents idiosyncratic labor productivity)
% Age
% Permanent agent types

% Where the paper is silent, the model follows CKK2009's own Fortran codes (their replication package, doi:10.3886/E113284V1).
% The pdf in LatexDoc lists the places where the Fortran pins down something the paper does not.

%% Run infrastructure (diary, paths, output folders)
% Record the full run (incl. any error) to CKK2009_Diary.txt, fresh each
% run (diary otherwise appends; if a run errors mid-way the diary stays on
% and captures the error, and the next run's header cleans up and restarts)
savename='CKK2009'; % the separable-utility model (parts 7-9) saves as CKK2009sep_*

diary off
if exist(['./',savename,'_Diary.txt'],'file'), delete(['./',savename,'_Diary.txt']); end
diary(['./',savename,'_Diary.txt'])

% Subcodes (ReturnFn, ConsumptionFn, IncomeTaxRevenueFn, SocialWelfare) live in ./CKK2009subcodes/;
% MATLAB does not search subfolders of the working directory, so put it on
% the path. Note this does NOT change cwd, so the './SavedOutput/...' paths
% still resolve to here.
addpath('./CKK2009subcodes');

% To run on server, we need to tell Matlab where to find VFI Toolkit
if exist('./VFIToolkit-matlab','dir'); addpath(genpath('./VFIToolkit-matlab/')); end

% Output folders
if ~exist('SavedOutput','dir'); mkdir('SavedOutput'); end
if ~exist('./SavedOutput/Graphs','dir'); mkdir('./SavedOutput/Graphs'); end
if ~exist('./SavedOutput/LatexInputs','dir'); mkdir('./SavedOutput/LatexInputs'); end

Params.headlessFigures=1; % set to 1 to render figures offscreen (needed for headless MATLAB, e.g. the server); PNGs still saved
if Params.headlessFigures==1
    set(0,'DefaultFigureVisible','off');
end

doPart=ones(1,11); % all parts
doDebtLevels=[1,1,1,1,1]; % part 11: which of the five debt levels (debt/GDP -1.00, -0.20, 0, 0.20, 1.00) this run works on (part 11 is long, so it can be run a few debt levels at a time; it resumes from its progress file)
% Main model (non-separable utility, Tables 2-3, Figure 1):
% doPart(1): pre-GE check: solve model at the initial-guess prices in the benchmark tax system (VFI, agent dist, GE conditions)
% doPart(2): benchmark (US tax system) general eqm, and its aggregates, welfare and life-cycle profiles -> SavedOutput/CKK2009_benchmark.mat
% doPart(3): optimal tax search: a general eqm at every point of a grid over (tau_kappa0, tau_kappa1, tau_k), 9x11x15, each
%            warm-started from the nearest already-solved neighbour; resumable (progress saved after every point) -> SavedOutput/CKK2009_gridsearch.mat
%            [CKK2009 do the same on a 1x5x11 grid (their GRIDTAX.F90), which part 6 reproduces as a check]
% doPart(4): general eqm at the optimal tax system, Table 2 and Figure 1                                    -> SavedOutput/CKK2009_optimal.mat
% doPart(5): Table 3, decomposition of the welfare gain (CKK2009 footnote 18)                               -> SavedOutput/CKK2009_Table3.mat
% doPart(6): check: CKK2009's own 55-point grid (GRIDTAX.F90), a general eqm at each candidate tax system,
%            compared with the part-3 optimum if that exists; resumable                                    -> SavedOutput/CKK2009_gridcheck.mat
% Separable utility (Section VC, Table 5); changes preferences and the labor productivity process, everything else as the main model:
% doPart(7): benchmark general eqm, separable utility                                                      -> SavedOutput/CKK2009sep_benchmark.mat
% doPart(8): optimal tax search, separable utility, part-3 grid recentred on CKK2009's optimum; resumable    -> SavedOutput/CKK2009sep_gridsearch.mat
% doPart(9): general eqm at the optimal tax system, separable utility, Table 5                             -> SavedOutput/CKK2009sep_optimal.mat
% Check:
% doPart(10): labour grid test: Table 2 with CKK2009's 66-point labour grid instead of 200 points, at the part-3 optimum and at
%             CKK2009's optimum, to see whether the hours/leisure gap to CKK2009 comes from the labour grid -> SavedOutput/CKK2009_labourgrid.mat
% Table 6:
% doPart(11): government debt: for each debt/GDP level (doDebtLevels picks which), a benchmark general eqm with debt then an optimal
%             (tau_k, tau_l) search with a flat labor tax above a deduction; resumable; Table 6 once all five levels are done -> SavedOutput/CKK2009_debt.mat
% A part that is switched off loads what later parts need from its .mat (only named
% variables, never a whole workspace: .mat files store stale function handles).
% Setup (parameters, grids, functions) always runs, it is cheap.
% A joint CMA-ES over taxes and prices (with a penalty on the general eqm conditions) was tried instead of the grid search and did not work.

figure_c=0;

% Remark: the parameters alpha and alpha_i are completely unrelated.

% Remark: Towards the end of CKK2009, pgs 44-45, there are a few model experiments which are not done as part of this replication as their
% results do not appear in any of the Tables or Figures of the original paper.

%% Grid sizes
Params.J=81; % Number of period in life-cycle (represents ages 20 to 100)
Params.M=2; % Number of permanent types of agent.

n_l=200; % Labor supply (CKK2009 Fortran: 66 points on [0,0.99])
n_a=1001; % Assets (CKK2009 Fortran: 101 points on [0,75], with interpolation)
n_z=7; % Idiosyncratic labor productivity shocks
N_j=Params.J; % Number of periods in finite horizon.
N_i=Params.M; % Number of permanent types of agent.

%% Set model parameters

% Preference parameters
% CKK2009 Fortran PARAMS.F90 (beta_NS, gamma, sigma); Table 1 rounds beta to 1.001
Params.beta=1.00093; % Note that once this is combined with the conditional probability of survival it gives numbers that are typically less than 1.
Params.gamma_c=0.377; % Consumption share (CKK2009 call this gamma)
Params.gamma=4; % Risk aversion (CKK2009 call this sigma)
% Only used by the separable utility (parts 7-9)
Params.gamma_l=0;
Params.chi=0;
Params.Model_AltUtilityFn=0; % 0 is non-separable utility (parts 1-6), 1 is separable utility (parts 7-9); passed to the return fn

% %Technology parameters
Params.A=1; % Aggregate productivity scale factor
Params.alpha=0.36; % Capital share
Params.delta=0.0833; % Depreciation rate

%People become economically active (j=1) at age 20, retire at 65, and max age is 100
Params.J=N_j; %=100-20+1
Params.Jr=46; % =65-20+1
Params.agej=1:1:Params.J;
Params.age=19+Params.agej; % for graphs (j=1 is age 20)

% Population growth of 1.1%
Params.n=0.011;

% Government tax and spending
% Benchmark (US) tax system: income tax is Gouveia-Strauss on total income (labor and capital), and depends on three parameters
Params.taxsystem=1; % 1=benchmark (Gouveia-Strauss on total income); 2=reform (Gouveia-Strauss on labor income, flat tau_k on capital income)
Params.tau_kappa0=0.258;
Params.tau_kappa1=0.768;
% tau_kappa2 is set as part of general eqm; is used to ensure government budget balance. The code works with the deduction
% taxdeduction=tau_kappa2^(-1/tau_kappa1) instead of tau_kappa2 itself (the two are equivalent; see the GE section below and the LaTeX appendix).
Params.tau_k=0; % In the benchmark there is no separate capital income tax (capital income is in the Gouveia-Strauss base)
Params.tau_ss=0.124; % CKK2009, Table 1; this is the social security payroll tax rate (half of this is paid by employer and half by employee)
% Social Security benefits SS are set as part of general equilibrium
% Social Security taxes are levied on labor income up to ybar, a multiple of average income
Params.ybardivYtarget=87000/37748; % CKK2009 Fortran PARAMS.F90 maxSSrat=87000/37748=2.305 (maxSS=maxSSrat*Y/sum(Nu) in RESID.F90)
% ybar itself is set as part of general eqm
Params.tau_c=0.05; % CKK2009, Table 1; this is the tax rate on consumption
% G is set as part of the benchmark general eqm (G/Y=0.17), and then kept constant across tax experiments
Params.GdivYtarget=0.17;

% Probability of surviving, conditional on being alive, from Bell & Miller (2002) (CKK2009, Table 1 on pg 32)
% Taken from CKK2009 Fortran DEMOGRAPHICS.F90: population numbers pop(j) at ages 20 to 100, surv(j)=pop(j+1)/pop(j), surv(J)=0
pop=[197316,197141,196959,196770,196580,196392,196205,196019,195830,195634,195429,195211,194982,194739,194482,194211,193924,193619,193294,192945,...
    192571,192169,191736,191271,190774,190243,189673,189060,188402,187699,186944,186133,185258,184313,183290,182181,180976,179665,178238,176689,...
    175009,173187,171214,169064,166714,164147,161343,158304,155048,151604,147990,144189,140180,135960,131532,126888,122012,116888,111506,105861,...
    99957,93806,87434,80882,74204,67462,60721,54053,47533,41241,35259,29663,24522,19890,15805,12284,9331,6924,5016,3550,2454];
Params.sj=[pop(2:end)./pop(1:end-1),0];

% Age profile of productivity (based on lifetime profile of earnings, Hansen 1993), epsilon_j
% Taken from CKK2009 Fortran DEMOGRAPHICS.F90 ephansen (45 working ages, zero from retirement)
epsilon_j=[1.0000,1.0719,1.1438,1.2158,1.2842,1.3527,1.4212,1.4897,1.5582,1.6267,1.6952,1.7217,1.7438,1.7748,1.8014,1.8279,1.8545,1.8810,1.9075,1.9341,...
    1.9606,1.9623,1.9640,1.9658,1.9675,1.9692,1.9709,1.9726,1.9743,1.9760,1.9777,1.9700,1.9623,1.9546,1.9469,1.9392,1.9315,1.9238,1.9161,1.9084,...
    1.9007,1.8354,1.7701,1.7048,1.6396];
Params.epsilon_j=[epsilon_j,zeros(1,Params.J-Params.Jr+1)];
% Retirees cannot work. Done by I_j, an indicator for working age, which in practice is multiplied by epsilon_j.
Params.I_j=[ones(1,Params.Jr-1),zeros(1,Params.J-Params.Jr+1)];

% Permanent types of ability (CKK2009, pg 33)
Params.sigmasq_alpha=0.14; % CKK2009, Table 1 on pg 32
Params.sigma_alpha=sqrt(Params.sigmasq_alpha);
Params.alpha_i=[exp(-Params.sigma_alpha);exp(Params.sigma_alpha)];
Params.prob_alpha_i=0.5; % CKK2009, pg 33 set population weights for each permanent type to half.

% Idiosyncratic shocks to labour productivity
% CKK2009, pg 33. log(z) is AR(1) with persistence rho_z, discretized with seven states.
% The Fortran (LABOR.F90) uses Tauchen-Hussey (Markov.f, GHQUAD.DAT) with innovation variance
% theta(3)=(sigmaeps*(1-rho**2)**(1/2))**2; in Fortran (1/2) is integer division =0, so this is
% sigmaeps^2=0.0289, i.e. 0.0289 is the variance of the INNOVATION (not the unconditional variance).
Params.rho_z=0.98; % CKK2009 call this rho.
Params.sigma_z=0.17; % CKK2009 Fortran sigmaeps; sigma_z^2=0.0289

%% Grids
l_grid=linspace(0,0.99,n_l)'; % CKK2009 Fortran GRID.F90: maxl=0.99

a_grid=75*(linspace(0,1,n_a).^2.5)'; % CKK2009 Fortran GRID.F90: scale=75, curv=2.5

tauchenhusseyoptions.baseSigma=Params.sigma_z; % original Tauchen-Hussey (as Markov.f), not the Floden variant the toolkit defaults to
tauchenhusseyoptions.verbose=0; % the toolkit's 'use Farmer-Toda instead' comment does not apply: we are matching CKK's Fortran
[z_grid, pi_z]=discretizeAR1_TauchenHussey(0,Params.rho_z,Params.sigma_z,n_z,tauchenhusseyoptions); %[states, transmatrix], transmatix is (z,zprime)
z_grid=exp(z_grid);
% Normalize z to have mean one under its stationary distribution (Fortran LABOR.F90, where z is eta: eta=eta/(sum(pistat*eta)))
z_statdist=ones(n_z,1)/n_z;
for tt=1:10000
    z_statdist=pi_z'*z_statdist;
end
z_grid=z_grid/sum(z_statdist.*z_grid);
fprintf('Discretized log(z): unconditional variance %8.4f (continuous AR(1) has %8.4f) \n', sum(z_statdist.*(log(z_grid)-sum(z_statdist.*log(z_grid))).^2), Params.sigma_z^2/(1-Params.rho_z^2))

%% Get into format for VFI Toolkit
d_grid=l_grid;

n_d=n_l;

%% General equilibrium, and initial parameter values for the general eqm parameters
% Note: since we use Cobb-Douglas prodn fn and only look at stationary eqm
% we don't actually need w here as it is just a function of r in any case.
GEPriceParamNames={'r','w','G','SS','ybar','taxdeduction','Tr_beq'};
% Initial guesses: close to the benchmark eqm (originally found from back-of-envelope guesses r=0.05, w=1.1, G=0.13, SS=0.3, ybar=1.8, tau_kappa2=1.8, Tr_beq=0.03)
Params.r=0.0504; % interest rate on assets
Params.w=1.1172; % wages
Params.G=0.1563; % Government spending
Params.SS=0.3709; % Social security benefits
Params.ybar=2.1190; % ybar is multiple-of-avg-income up to which social security payroll taxes are paid
Params.taxdeduction=1.9933^(-1/0.768); % =0.407, the Gouveia-Strauss deduction d, set to balance government budget deficit (a benchmark eqm with kappa2=1.9933, and d=kappa2^(-1/kappa1))
Params.Tr_beq=0.0266; % Accidental bequests

%% Now, create the return function
DiscountFactorParamNames={'beta','sj'};

Params.CEV=0; % multiplies consumption by (1+CEV) in the return fn; only nonzero in the welfare calculations that use ValueFnFromPolicy (doPart(5), doPart(9))
ReturnFn=@(l,aprime,a,z,r,w,tau_k,tau_ss,ybar,tau_c,SS,chi,gamma_c,gamma_l,gamma,epsilon_j,alpha_i,I_j,Tr_beq,tau_kappa0,tau_kappa1,taxdeduction,taxsystem,Model_AltUtilityFn,CEV) ConesaKitaoKrueger2009_ReturnFn(l,aprime,a,z,r,w,tau_k,tau_ss,ybar,tau_c,SS,chi,gamma_c,gamma_l,gamma,epsilon_j,alpha_i,I_j,Tr_beq,tau_kappa0,tau_kappa1,taxdeduction,taxsystem,Model_AltUtilityFn,CEV);

vfoptions.divideandconquer=1;
vfoptions.gridinterplayer=1;
vfoptions.ngridinterp=50;
vfoptions.verbose=0;
simoptions.gridinterplayer=vfoptions.gridinterplayer;
simoptions.ngridinterp=vfoptions.ngridinterp;

%% Distribution across the two permanent types of agent
Params.alpha_i_dist=[Params.prob_alpha_i; 1-Params.prob_alpha_i];
PTypeDistParamNames={'alpha_i_dist'};

%% Calculate the population distribution across the ages (population at time
% t is made stationary by dividing it by \Pi_{i=1}^{t} (1+n_{i}) (product of all
% growth rates up till current period))
% CKK2009 uses mewj, but has different notation for sj (calls it psi_j). The VFI Toolkit needs to give
% it a name so that it can be automatically used when calculating model outputs.
Params.mewj=ones(1,Params.J);
for jj=2:Params.J
    Params.mewj(jj)=Params.mewj(jj-1)*(1/(1+Params.n))*Params.sj(jj-1);
end
Params.mewj=Params.mewj/sum(Params.mewj); % normalize to measure one
AgeWeightsParamNames={'mewj'}; % Many finite horizon models apply different weights to different 'ages'; eg., due to survival rates or population growth rates.

%% Initial distribution of agents at birth (j=1)
% Note that this is the same for both agent types (is independent of agent type)
jequaloneDist=zeros(n_a,n_z);
jequaloneDist(1,1+floor(n_z/2))=1; % CKK2009, pg 35 "all newborn households start with zero assets and average labor producitivity"

%% Functions to evaluate
% Aggregate assets K (of the living; the capital stock is K+Tr, see the general eqm eqns)
FnsToEvaluate.K = @(d,aprime,a,z) a;
% Aggregate effective labour supply (in efficiency units), CKK2009 calls this N
FnsToEvaluate.N = @(d,aprime,a,z,I_j,alpha_i,epsilon_j) I_j*alpha_i*epsilon_j*z*d;
% Tr, accidental bequest transfers % The divided by (1+n) is due to population growth and because this is Tr_{t+1}
FnsToEvaluate.Tr = @(d,aprime,a,z,sj,n) (1-sj)*aprime/(1+n);
% Consumption
FnsToEvaluate.C = @(d,aprime,a,z,r,w,tau_k,tau_ss,ybar,tau_c,SS,epsilon_j,alpha_i,I_j,Tr_beq,tau_kappa0,tau_kappa1,taxdeduction,taxsystem) ConesaKitaoKrueger2009_ConsumptionFn(d,aprime,a,z,r,w,tau_k,tau_ss,ybar,tau_c,SS,epsilon_j,alpha_i,I_j,Tr_beq,tau_kappa0,tau_kappa1,taxdeduction,taxsystem);
% Income tax revenue (labor and capital)
FnsToEvaluate.IncomeTaxRevenue = @(d,aprime,a,z,r,w,tau_k,tau_ss,ybar,epsilon_j,alpha_i,I_j,Tr_beq,tau_kappa0,tau_kappa1,taxdeduction,taxsystem) ConesaKitaoKrueger2009_IncomeTaxRevenueFn(d,aprime,a,z,r,w,tau_k,tau_ss,ybar,epsilon_j,alpha_i,I_j,Tr_beq,tau_kappa0,tau_kappa1,taxdeduction,taxsystem);
% Mass of retirees (note that this could be calculated directly as is exogenous)
FnsToEvaluate.MassRetired = @(d,aprime,a,z,I_j) 1-I_j;
% Total social security tax revenue
FnsToEvaluate.SSrevenue = @(d,aprime,a,z,w,tau_ss,ybar,I_j,alpha_i,epsilon_j) tau_ss*min(w*I_j*alpha_i*epsilon_j*z*d,ybar);

% Additional aggregates for Table 2
FnsToEvaluate_Extra.HoursWorked = @(d,aprime,a,z,I_j) I_j*d; % Hours worked (divided by the mass of working age to get average hours of workers, as Fortran DISTRIBUTION.F90)
FnsToEvaluate_Extra.Leisure = @(d,aprime,a,z) 1-d; % Aggregate leisure (for the leisure level effect in Table 3)

% Life cycle profiles for Figure 1
FnsToEvaluate_LifeCycleProfiles.assets = @(d,aprime,a,z) a;
FnsToEvaluate_LifeCycleProfiles.hoursworked = @(d,aprime,a,z) d;
FnsToEvaluate_LifeCycleProfiles.consumption = @(d,aprime,a,z,r,w,tau_k,tau_ss,ybar,tau_c,SS,epsilon_j,alpha_i,I_j,Tr_beq,tau_kappa0,tau_kappa1,taxdeduction,taxsystem) ConesaKitaoKrueger2009_ConsumptionFn(d,aprime,a,z,r,w,tau_k,tau_ss,ybar,tau_c,SS,epsilon_j,alpha_i,I_j,Tr_beq,tau_kappa0,tau_kappa1,taxdeduction,taxsystem);
FnsToEvaluate_LifeCycleProfiles.incometax = @(d,aprime,a,z,r,w,tau_k,tau_ss,ybar,epsilon_j,alpha_i,I_j,Tr_beq,tau_kappa0,tau_kappa1,taxdeduction,taxsystem) ConesaKitaoKrueger2009_IncomeTaxRevenueFn(d,aprime,a,z,r,w,tau_k,tau_ss,ybar,epsilon_j,alpha_i,I_j,Tr_beq,tau_kappa0,tau_kappa1,taxdeduction,taxsystem);
% Log labor earnings, for the calibration diagnostic (CKK2009 pg 33: cross-sectional variance of log household labor income is
% 0.2735 at age 22 and 0.9 at age 60). Only meaningful for workers with positive hours, hence the conditional restriction below.
FnsToEvaluate_LifeCycleProfiles.logearnings = @(d,aprime,a,z,w,epsilon_j,alpha_i,I_j) log(max(w*epsilon_j*alpha_i*z*d*I_j,1e-8));
simoptions_lcp=simoptions; % life-cycle profiles also computed conditional on working (the restriction applies to all the FnsToEvaluate_LifeCycleProfiles)
simoptions_lcp.conditionalrestrictions.working = @(d,aprime,a,z,I_j) I_j*(d>0);

%% Set up the General Equilibrium conditions (on assets/interest rate, assuming a representative firm with Cobb-Douglas production function)
% The capital stock is the assets of the living plus the accidental bequests (Fortran RESID.F90: As=K*(1+n), As is all aprime)
% Recall that GEPriceParamNames={'r','w','G','SS','ybar','taxdeduction','Tr_beq'};
% interest rate equals marginal product of capital (net of depreciation) (eqn 9)
GeneralEqmEqns.CapitalMarket = @(r,K,Tr,N,A,alpha,delta) r-(A*(alpha)*((K+Tr)^(alpha-1))*(N^(1-alpha))-delta); % Rate of return on assets is related to Marginal Product of Capital
GeneralEqmEqns.LaborMarket = @(w,K,Tr,N,A,alpha) w-(A*(1-alpha)*((K+Tr)^(alpha))*(N^(-alpha))); % wage is related to Marginal Product of (effective) Labor
% G as fraction of Y is equal to GdivYtarget (benchmark only; G is then held fixed across tax experiments)
GeneralEqmEqns.GovSizeTarget = @(G,K,Tr,N,GdivYtarget,A,alpha) G-GdivYtarget*(A*((K+Tr)^(alpha))*(N^(1-alpha)));
% SS benefits are equal to the amount raised by the social security payroll taxes (eqn 11)
GeneralEqmEqns.SSbalance = @(SS,MassRetired,SSrevenue) SS*MassRetired-SSrevenue;
% ybar divided by Y is equal to ybardivYtarget
GeneralEqmEqns.ybarTarget = @(ybar,K,Tr,N,ybardivYtarget,A,alpha) ybar-ybardivYtarget*(A*((K+Tr)^(alpha))*(N^(1-alpha)));
% Government budget balance (role of taxdeduction is via IncomeTaxRevenue)
GeneralEqmEqns.GovBudgetBalance = @(G,IncomeTaxRevenue,tau_c,C) G-(IncomeTaxRevenue+tau_c*C); % Government budget balance
% Accidental bequests (eqn 12)
GeneralEqmEqns.AccBeqBalance = @(Tr_beq,Tr) Tr_beq-Tr;

% CKK2009's codes solve the general eqm by a damped fixed-point iteration (EVALUATE.f90 calls NEWTON.f90, which despite the name is
% not a Newton method: new price guess = 0.8*old + 0.2*'implied by the model'). heteroagentoptions.fminalgo=5 is that shooting algorithm;
% fminalgo=9 is Anderson acceleration of the same fixed-point map (same howtoupdate rules define the map), with a safeguard that falls
% back to a plain shooting step whenever an Anderson step would increase the residual. Damping 0.3 on the prices (0.1 is over-damped).
heteroagentoptions.fminalgo=9;
heteroagentoptions.fminalgo9.howtoupdate={...
    'CapitalMarket','r',0,0.3;...  % CaptialMarket GE condition will be positive if r is too big, so subtract
    'LaborMarket','w',0,0.3;... % LaborMarket GE condition will be positive if w is too big, so subtract
    'GovSizeTarget','G',0,0.3;... % GovSizeTarget GE condition will be positive if G is too big, so subtract
    'SSbalance','SS',0,0.3;... % SSbalance GE condition will be positive if SS is too big, so subtract
    'ybarTarget','ybar',0,0.3;... % ybarTarget GE condition will be positive if ybar is too big, so subtract
    'GovBudgetBalance','taxdeduction',0,2;... % GovBudgetBalance GE condition will be positive if taxdeduction is too big (revenue too low), so subtract.
    ... % Factor 2: dRevenue/d(taxdeduction) is about -tau_kappa0*(mass paying income tax), roughly -0.2, so 2 is ~0.4 of a Newton step.
    ... % The deduction, not tau_kappa2, is the price: at kappa1=6-8 the budget needs kappa2~1.5e4 (against ~2 at the benchmark), so additive steps on kappa2 take thousands of iterations.
    'AccBeqBalance','Tr_beq',0,0.3;... % AccBeqBalance GE condition will be positive if Tr_beq is too big, so subtract
    };
heteroagentoptions.anderson.memory=5;
heteroagentoptions.anderson.maxiter=1000;
heteroagentoptions.anderson.safeguard=1; % one extra model evaluation per Anderson step, buys the fallback to shooting
heteroagentoptions.toleranceGEcondns=1e-5; % 1e-5 not 1e-4: at 1e-4, welfare differences between neighbouring tax systems (~0.01pp) are the same size as the noise from GE residuals
heteroagentoptions.constrainpositive={'taxdeduction'}; % a negative deduction would make taxdeduction^(-tau_kappa1) complex (and the GPU code error)
heteroagentoptions.verbose=1;

% In the tax reforms G is fixed at its benchmark level, so drop GovSizeTarget and G
GEPriceParamNames_reform={'r','w','SS','ybar','taxdeduction','Tr_beq'};
GeneralEqmEqns_reform=rmfield(GeneralEqmEqns,'GovSizeTarget');
heteroagentoptions_reform=heteroagentoptions;
% Some tax systems on the grid have no equilibrium: with a low tau_kappa0 and a low tau_k, even a zero deduction does not raise enough
% revenue to pay for G (CKK2009 pg 35: '(kappa0,kappa1,tau_k) are restricted by the requirement that there has to exist a corresponding
% kappa2 that balances the budget'). The solver then pushes the deduction to zero and runs to maxiter (hours per such point).
% Points that do have an equilibrium converge in well under 100 iterations from a warm start (a few minutes), so cap at 100.
heteroagentoptions_reform.anderson.maxiter=100;
heteroagentoptions_reform.fminalgo9.howtoupdate=heteroagentoptions.fminalgo9.howtoupdate([1,2,4,5,6,7],:);

Params_init=Params; % the separable-utility model (parts 7-9) starts again from these (benchmark taxes, initial-guess prices)

%% doPart(1): Pre-GE check
if doPart(1)==1
    fprintf('doPart(1): Pre-GE check at the initial-guess prices (benchmark tax system) \n')
    tic;
    [V, Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,N_i, d_grid, a_grid, z_grid, pi_z, ReturnFn, Params, DiscountFactorParamNames,vfoptions);
    vftime=toc;
    tic;
    StationaryDist=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,Policy,n_d,n_a,n_z,N_j,N_i,pi_z,Params,simoptions);
    disttime=toc;
    fprintf('Runtimes: ValueFnIter %8.2f seconds, StationaryDist %8.2f seconds \n', vftime, disttime)
    AggVars=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate, Params,n_d,n_a,n_z,N_j,N_i,d_grid, a_grid, z_grid, simoptions);
    AggVarNames=fieldnames(FnsToEvaluate);
    for ff=1:length(AggVarNames)
        fprintf('  AggVars.%s: %8.4f \n',AggVarNames{ff},AggVars.(AggVarNames{ff}).Mean)
    end
    heteroagentoptions_eval=heteroagentoptions;
    heteroagentoptions_eval.maxiter=0; % just evaluate the GE conditions at the initial guess
    [~,GeneralEqmConditions_init]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, N_i, [], pi_z, d_grid, a_grid, z_grid,jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightsParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions_eval,simoptions,vfoptions);
    fprintf('GE conditions at the initial guess: \n')
    disp(GeneralEqmConditions_init)
end

%% doPart(2): Benchmark (US tax system) general eqm
if doPart(2)==1
    fprintf('doPart(2): Benchmark general eqm \n')
    Params.taxsystem=1;
    tic;
    [p_eqm_0,GeneralEqmConditions_0]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, N_i, [], pi_z, d_grid, a_grid, z_grid,jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, AgeWeightsParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions,simoptions,vfoptions);
    GEtime_0=toc;
    for pp=1:length(GEPriceParamNames)
        Params.(GEPriceParamNames{pp})=p_eqm_0.(GEPriceParamNames{pp});
    end
    fprintf('Benchmark general eqm took %8.2f seconds \n',GEtime_0)
    disp(p_eqm_0)
    disp(GeneralEqmConditions_0)

    % Calculate some aggregate variables in the benchmark economy
    [V, Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,N_i, d_grid, a_grid, z_grid, pi_z, ReturnFn, Params, DiscountFactorParamNames,vfoptions);
    StationaryDist=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,Policy,n_d,n_a,n_z,N_j,N_i,pi_z,Params, simoptions);
    AggVars=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate, Params, n_d, n_a, n_z,N_j,N_i, d_grid, a_grid, z_grid, simoptions);
    AggVarsExtra=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate_Extra, Params, n_d, n_a, n_z,N_j,N_i, d_grid, a_grid, z_grid, simoptions);
    Stats_0.AvgHoursWorked=AggVarsExtra.HoursWorked.Mean/(1-AggVars.MassRetired.Mean); % average hours of the working age
    Stats_0.N=AggVars.N.Mean;
    Stats_0.K=AggVars.K.Mean+AggVars.Tr.Mean;
    Stats_0.Y=Params.A*(Stats_0.K^Params.alpha)*(Stats_0.N^(1-Params.alpha));
    Stats_0.C=AggVars.C.Mean;
    Stats_0.Leisure=AggVarsExtra.Leisure.Mean;
    % Welfare in the benchmark (needed to later calculate the CEV; pg 36 of CKK2009): newborn with zero assets, middle z, averaged over the two permanent types
    Wcl_0=sum(Params.(PTypeDistParamNames{1}).*[V.ptype001(1,1+floor(n_z/2),1);V.ptype002(1,1+floor(n_z/2),1)]);
    fprintf('Benchmark: K/Y=%8.4f, G/Y=%8.4f, r=%8.4f, average hours of working age=%8.4f, welfare=%8.6f \n', Stats_0.K/Stats_0.Y, Params.G/Stats_0.Y, Params.r, Stats_0.AvgHoursWorked, Wcl_0)

    AgeConditionalStats_0=LifeCycleProfiles_FHorz_Case1_PType(StationaryDist,Policy,FnsToEvaluate_LifeCycleProfiles,Params,n_d,n_a,n_z,N_j,N_i,d_grid,a_grid,z_grid,simoptions_lcp);
    fprintf('Calibration diagnostic: variance of log earnings of workers at age 22 is %8.4f (CKK2009 target 0.2735), at age 60 is %8.4f (target 0.9) \n', AgeConditionalStats_0.working.logearnings.Variance(3), AgeConditionalStats_0.working.logearnings.Variance(41))

    % Want to check that the asset grid has appropriate maximum
    fprintf('Following are to check that max value of grid on assets is large enough: \n')
    fprintf('  Number of points that choose the max assets is %i for PType 1 and %i for PType 2 \n', sum(sum(sum(Policy.ptype001(2,:,:,:)==n_a))), sum(sum(sum(Policy.ptype002(2,:,:,:)==n_a))) )
    fprintf('  Mass of agents on top 50  asset points is %8.12f for PType 1 and %8.12f for PType 2 \n', sum(sum(sum(StationaryDist.ptype001(end-49:end,:,:)))), sum(sum(sum(StationaryDist.ptype002(end-49:end,:,:)))) )
    fprintf('  Mass of agents on top 200 asset points is %8.12f for PType 1 and %8.12f for PType 2 \n', sum(sum(sum(StationaryDist.ptype001(end-199:end,:,:)))), sum(sum(sum(StationaryDist.ptype002(end-199:end,:,:)))) )

    Params_0=Params;
    Policy_0=Policy;
    save(['./SavedOutput/',savename,'_benchmark.mat'],'p_eqm_0','GeneralEqmConditions_0','GEtime_0','Params_0','Stats_0','Wcl_0','AgeConditionalStats_0','Policy_0')
elseif any(doPart([3:6,10,11])) % later parts need the benchmark
    load(['./SavedOutput/',savename,'_benchmark.mat'],'p_eqm_0','GeneralEqmConditions_0','GEtime_0','Params_0','Stats_0','Wcl_0','AgeConditionalStats_0','Policy_0')
    for pp=1:length(GEPriceParamNames)
        Params.(GEPriceParamNames{pp})=p_eqm_0.(GEPriceParamNames{pp});
    end
end
% From here on G is fixed at its benchmark level

%% doPart(3): Optimal tax search: general eqm at every point of a grid over the three tax parameters
% The optimal tax system maximizes ex-ante newborn welfare (eqn 26) over (tau_k, tau_kappa0, tau_kappa1), with the deduction (equivalently tau_kappa2) balancing the
% budget as part of the general eqm. Nested grid search, as CKK2009 do (their grid is 1x5x11, part 6), but 10x10x15 here.
% Loop order has tau_k innermost (its grid is the finest, so neighbouring equilibria are closest); each point is warm-started from the
% nearest already-solved neighbour (previous tau_k, else previous tau_kappa1, else previous tau_kappa0, else the benchmark prices).
% Resumable: progress is saved after every point, and points already in the progress file are skipped.
% Grid ranges are mine, centred on CKK2009's reported optimum (tau_k=0.36, tau_kappa0=0.23, tau_kappa1 approx 7); 9x11x15=1485 points
% (part 8 uses the same grid for the separable utility)
tau_kappa0_vec=0.18:0.02:0.34; % 9 values. Lower bound 0.18 (not 0.14) because below that many of the general eqm cannot solve the budget
% constraint: even a zero deduction does not raise enough revenue, and the deduction is constrained d>=0
tau_kappa1_vec=[2:2:20,Inf]; % CKK2009's grid was 6 to 8; Fehr & Kindermann (2015) found a different optimum. Inf is the limit, a flat tax
% at rate tau_kappa0 above the deduction (included because welfare is still creeping up at tau_kappa1=20)
tau_k_vec=linspace(0.22,0.50,15); % step 0.02
if doPart(3)==1
    fprintf('doPart(3): optimal tax search on a %i x %i x %i grid over (tau_kappa0, tau_kappa1, tau_k) \n', length(tau_kappa0_vec), length(tau_kappa1_vec), length(tau_k_vec))
    Params.taxsystem=2;
    GridWelfare=nan(length(tau_kappa0_vec),length(tau_kappa1_vec),length(tau_k_vec));
    GridCEV=nan(length(tau_kappa0_vec),length(tau_kappa1_vec),length(tau_k_vec));
    GridGEcondns=nan(length(tau_kappa0_vec),length(tau_kappa1_vec),length(tau_k_vec));
    GridTimes=nan(length(tau_kappa0_vec),length(tau_kappa1_vec),length(tau_k_vec));
    GridPrices=nan(length(tau_kappa0_vec),length(tau_kappa1_vec),length(tau_k_vec),length(GEPriceParamNames_reform));
    if exist(['./SavedOutput/',savename,'_gridsearch_progress.mat'],'file')
        temp=load(['./SavedOutput/',savename,'_gridsearch_progress.mat'],'GridWelfare','GridCEV','GridGEcondns','GridTimes','GridPrices');
        % Copy the saved points into the leading block (so a grid that is extended by appending values keeps its done points)
        [s1,s2,s3]=size(temp.GridWelfare);
        GridWelfare(1:s1,1:s2,1:s3)=temp.GridWelfare; GridCEV(1:s1,1:s2,1:s3)=temp.GridCEV; GridGEcondns(1:s1,1:s2,1:s3)=temp.GridGEcondns; GridTimes(1:s1,1:s2,1:s3)=temp.GridTimes; GridPrices(1:s1,1:s2,1:s3,:)=temp.GridPrices;
        fprintf('doPart(3): resuming, %i of %i grid points already done \n', sum(~isnan(GridWelfare(:))), numel(GridWelfare))
    end
    for ii1=1:length(tau_kappa0_vec)
        Params.tau_kappa0=tau_kappa0_vec(ii1);
        for ii2=1:length(tau_kappa1_vec)
            Params.tau_kappa1=tau_kappa1_vec(ii2);
            for ii3=1:length(tau_k_vec)
                if ~isnan(GridWelfare(ii1,ii2,ii3))
                    continue % already done (resumed run)
                end
                Params.tau_k=tau_k_vec(ii3);
                % Warm start from the nearest already-solved neighbour
                % (only from neighbours that had a general eqm: a failed point's prices have the deduction at zero)
                if ii3>1 && GridGEcondns(ii1,ii2,ii3-1)<1e-3
                    warmstart=shiftdim(GridPrices(ii1,ii2,ii3-1,:),3);
                elseif ii2>1 && GridGEcondns(ii1,ii2-1,ii3)<1e-3
                    warmstart=shiftdim(GridPrices(ii1,ii2-1,ii3,:),3);
                elseif ii1>1 && GridGEcondns(ii1-1,ii2,ii3)<1e-3
                    warmstart=shiftdim(GridPrices(ii1-1,ii2,ii3,:),3);
                else
                    warmstart=nan(length(GEPriceParamNames_reform),1);
                    for pp=1:length(GEPriceParamNames_reform)
                        warmstart(pp)=p_eqm_0.(GEPriceParamNames_reform{pp}); % benchmark prices
                    end
                end
                for pp=1:length(GEPriceParamNames_reform)
                    Params.(GEPriceParamNames_reform{pp})=warmstart(pp);
                end
                fprintf('doPart(3): point [%i,%i,%i], tau_kappa0=%8.4f, tau_kappa1=%8.4f, tau_k=%8.4f \n', ii1, ii2, ii3, Params.tau_kappa0, Params.tau_kappa1, Params.tau_k)
                tic;
                [p_eqm,GeneralEqmConditions]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, N_i, [], pi_z, d_grid, a_grid, z_grid,jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns_reform, Params, DiscountFactorParamNames, AgeWeightsParamNames, PTypeDistParamNames, GEPriceParamNames_reform,heteroagentoptions_reform,simoptions,vfoptions);
                GridTimes(ii1,ii2,ii3)=toc;
                for pp=1:length(GEPriceParamNames_reform)
                    Params.(GEPriceParamNames_reform{pp})=p_eqm.(GEPriceParamNames_reform{pp});
                    GridPrices(ii1,ii2,ii3,pp)=p_eqm.(GEPriceParamNames_reform{pp});
                end
                GEcondnsnames=fieldnames(GeneralEqmConditions);
                GridGEcondns(ii1,ii2,ii3)=0;
                for gg=1:length(GEcondnsnames)
                    GridGEcondns(ii1,ii2,ii3)=GridGEcondns(ii1,ii2,ii3)+abs(GeneralEqmConditions.(GEcondnsnames{gg}));
                end
                [V, ~]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,N_i, d_grid, a_grid, z_grid, pi_z, ReturnFn, Params, DiscountFactorParamNames,vfoptions);
                GridWelfare(ii1,ii2,ii3)=sum(Params.(PTypeDistParamNames{1}).*[V.ptype001(1,1+floor(n_z/2),1);V.ptype002(1,1+floor(n_z/2),1)]);
                GridCEV(ii1,ii2,ii3)=(GridWelfare(ii1,ii2,ii3)/Wcl_0)^(1/(Params.gamma_c*(1-Params.gamma)))-1;
                fprintf('   welfare=%8.6f, CEV=%8.4f percent, sum(abs(GE conditions))=%8.2e, GE solve took %8.1f seconds \n', GridWelfare(ii1,ii2,ii3), 100*GridCEV(ii1,ii2,ii3), GridGEcondns(ii1,ii2,ii3), GridTimes(ii1,ii2,ii3))
                save(['./SavedOutput/',savename,'_gridsearch_progress.mat'],'GridWelfare','GridCEV','GridGEcondns','GridTimes','GridPrices','tau_kappa0_vec','tau_kappa1_vec','tau_k_vec')
            end
        end
    end
    % Only tax systems that have a general eqm are candidates: a point where the solver stopped with the budget unbalanced
    % (deduction pushed to zero, revenue still short of G) shows a spuriously high welfare, because the government is not paying for G
    GridHasEqm=(GridGEcondns<1e-3);
    fprintf('%i of %i grid points have no general eqm (sum(abs(GE conditions))>1e-3), mostly low tau_kappa0 and low tau_k where even a zero deduction cannot fund G \n', sum(~GridHasEqm(:)), numel(GridHasEqm))
    GridWelfare_eqm=GridWelfare;
    GridWelfare_eqm(~GridHasEqm)=-Inf;
    [~,optindex]=max(GridWelfare_eqm(:));
    [opt1,opt2,opt3]=ind2sub(size(GridWelfare),optindex);
    gridoptimal_tau_vec=[tau_k_vec(opt3), tau_kappa0_vec(opt1), tau_kappa1_vec(opt2)]; % [tau_k, tau_kappa0, tau_kappa1]
    gridoptimal_prices=shiftdim(GridPrices(opt1,opt2,opt3,:),3); % in the order of GEPriceParamNames_reform
    fprintf('Grid search optimum: tau_k=%8.4f, tau_kappa0=%8.4f, tau_kappa1=%8.4f (CKK2009: 0.36, 0.23, approx 7) \n', gridoptimal_tau_vec)
    if any([opt1,opt2,opt3]==1) || opt1==length(tau_kappa0_vec) || (opt2==length(tau_kappa1_vec) && isfinite(tau_kappa1_vec(end))) || opt3==length(tau_k_vec) % tau_kappa1=Inf is the limit, not an edge
        fprintf('WARNING: the grid optimum is on the edge of the grid; extend the grid \n')
    end
    fprintf('GE solve times: mean %8.1f seconds, max %8.1f seconds; %i of %i points have sum(abs(GE conditions))>1e-3 \n', mean(GridTimes(:),'omitnan'), max(GridTimes(:)), sum(GridGEcondns(:)>1e-3), numel(GridGEcondns))
    for ii1=1:length(tau_kappa0_vec)
        fprintf('CEV (percent) for tau_kappa0=%8.4f, rows are tau_kappa1=[%s], columns are tau_k=[%s] \n', tau_kappa0_vec(ii1), num2str(tau_kappa1_vec), num2str(tau_k_vec))
        temp=100*shiftdim(GridCEV(ii1,:,:),1);
        temp(~shiftdim(GridHasEqm(ii1,:,:),1))=NaN; % NaN = no general eqm at this tax system
        disp(temp)
    end
    save(['./SavedOutput/',savename,'_gridsearch.mat'],'GridWelfare','GridCEV','GridGEcondns','GridHasEqm','GridTimes','GridPrices','gridoptimal_tau_vec','gridoptimal_prices','tau_kappa0_vec','tau_kappa1_vec','tau_k_vec')
elseif any(doPart([4:5,10])) % later parts need the optimal taxes
    load(['./SavedOutput/',savename,'_gridsearch.mat'],'gridoptimal_tau_vec','gridoptimal_prices')
end

%% doPart(4): General eqm at the optimal tax system, Table 2 and Figure 1
if doPart(4)==1
    fprintf('doPart(4): general eqm at the optimal tax system \n')
    Params.taxsystem=2;
    Params.tau_k=gridoptimal_tau_vec(1);
    Params.tau_kappa0=gridoptimal_tau_vec(2);
    Params.tau_kappa1=gridoptimal_tau_vec(3);
    for pp=1:length(GEPriceParamNames_reform)
        Params.(GEPriceParamNames_reform{pp})=gridoptimal_prices(pp);
    end
    % Re-solve the general eqm at the optimal taxes (starting from the grid-search eqm prices, so this is quick; just a double-check)
    [p_eqm_opt,GeneralEqmConditions_opt]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, N_i, [], pi_z, d_grid, a_grid, z_grid,jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns_reform, Params, DiscountFactorParamNames, AgeWeightsParamNames, PTypeDistParamNames, GEPriceParamNames_reform,heteroagentoptions_reform,simoptions,vfoptions);
    for pp=1:length(GEPriceParamNames_reform)
        Params.(GEPriceParamNames_reform{pp})=p_eqm_opt.(GEPriceParamNames_reform{pp});
    end
    disp(p_eqm_opt)
    disp(GeneralEqmConditions_opt)

    [V, Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,N_i, d_grid, a_grid, z_grid, pi_z, ReturnFn, Params, DiscountFactorParamNames,vfoptions);
    StationaryDist=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,Policy,n_d,n_a,n_z,N_j,N_i,pi_z,Params, simoptions);
    AggVars=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate, Params, n_d, n_a, n_z,N_j,N_i, d_grid, a_grid, z_grid, simoptions);
    AggVarsExtra=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate_Extra, Params, n_d, n_a, n_z,N_j,N_i, d_grid, a_grid, z_grid, simoptions);
    Stats_opt.AvgHoursWorked=AggVarsExtra.HoursWorked.Mean/(1-AggVars.MassRetired.Mean); % average hours of the working age
    Stats_opt.N=AggVars.N.Mean;
    Stats_opt.K=AggVars.K.Mean+AggVars.Tr.Mean;
    Stats_opt.Y=Params.A*(Stats_opt.K^Params.alpha)*(Stats_opt.N^(1-Params.alpha));
    Stats_opt.C=AggVars.C.Mean;
    Stats_opt.Leisure=AggVarsExtra.Leisure.Mean;
    Wcl_opt=sum(Params.(PTypeDistParamNames{1}).*[V.ptype001(1,1+floor(n_z/2),1); V.ptype002(1,1+floor(n_z/2),1)]); % (1,4,1,:) is no assets (1), average labor productivity (1+floor(n_z/2)), age one (1), both permanent types (:)

    % CEV, eqn (27) on page 36 of CKK2009. With the non-separable utility, u is homogeneous of degree gamma_c*(1-gamma) in c.
    CEV=(Wcl_opt/Wcl_0)^(1/(Params.gamma_c*(1-Params.gamma)))-1;

    AgeConditionalStats_opt=LifeCycleProfiles_FHorz_Case1_PType(StationaryDist,Policy,FnsToEvaluate_LifeCycleProfiles,Params,n_d,n_a,n_z,N_j,N_i,d_grid,a_grid,z_grid,simoptions_lcp);

    % Check if anyone is trying to leave the top of the asset grid
    fprintf('Following are to check that max value of grid on assets is large enough: \n')
    fprintf('  Number of points that choose the max assets is %i for PType 1 and %i for PType 2 \n', sum(sum(sum(Policy.ptype001(2,:,:,:)==n_a))), sum(sum(sum(Policy.ptype002(2,:,:,:)==n_a))) )
    fprintf('  Mass of agents on top 50  asset points is %8.12f for PType 1 and %8.12f for PType 2 \n', sum(sum(sum(StationaryDist.ptype001(end-49:end,:,:)))), sum(sum(sum(StationaryDist.ptype002(end-49:end,:,:)))) )

    % Table 2: percentage changes from the benchmark
    Table2_pch=100*[(Stats_opt.AvgHoursWorked-Stats_0.AvgHoursWorked)/Stats_0.AvgHoursWorked;...
        (Stats_opt.N-Stats_0.N)/Stats_0.N;...
        (Stats_opt.K-Stats_0.K)/Stats_0.K;...
        (Stats_opt.Y-Stats_0.Y)/Stats_0.Y;...
        (Stats_opt.C-Stats_0.C)/Stats_0.C;...
        CEV];
    Table2_CKK2009=[-0.56; -0.11; -6.64; -2.51; -1.63; 1.33]; % CKK2009 Table 2
    Table2_rownames={'Average Hours Worked','Total Labor Supply, N','Capital Stock, K','Output, Y','Aggregate Consumption, C','CEV'};
    fprintf('Optimal tax system: tau_k=%8.4f, tau_kappa0=%8.4f, tau_kappa1=%8.4f, deduction=%8.4f (=%6.3f of GDP per capita; kappa2=%10.2f) (CKK2009: 0.36, 0.23, 7.0; deduction $7,200 of $42,000 = 0.171) \n', Params.tau_k, Params.tau_kappa0, Params.tau_kappa1, Params.taxdeduction, Params.taxdeduction/Stats_opt.Y, Params.taxdeduction^(-Params.tau_kappa1))
    fprintf('Table2: Changes in Aggregate Variables in the Optimal Tax System (percent) \n')
    fprintf('%30s %12s %12s \n','Variable','Replication','CKK2009')
    for rr=1:length(Table2_rownames)
        fprintf('%30s %12.2f %12.2f \n',Table2_rownames{rr},Table2_pch(rr),Table2_CKK2009(rr))
    end

    FID = fopen(['./SavedOutput/LatexInputs/',savename,'_Table2.tex'], 'w');
    fprintf(FID, 'Changes in Aggregate Variables in the Optimal Tax System \\\\ \n');
    fprintf(FID, '\\begin{tabular*}{1.00\\textwidth}{@{\\extracolsep{\\fill}}lc} \n \\hline \\hline \n');
    fprintf(FID, ' Variable & Change in percent \\\\ \\hline \n');
    for rr=1:length(Table2_rownames)
        fprintf(FID, ' %s & %8.2f \\\\ \n',Table2_rownames{rr},Table2_pch(rr));
    end
    fprintf(FID, '\\hline \n \\end{tabular*} \n');
    fprintf(FID, '\\begin{minipage}[t]{1.00\\textwidth}{\\baselineskip=.5\\baselineskip \\vspace{.3cm} \\footnotesize{ \n');
    if isinf(Params.tau_kappa1)
        kappa1str='\infty';
    else
        kappa1str=sprintf('%4.1f',Params.tau_kappa1);
    end
    fprintf(FID, 'Note: Optimal tax system $\\tau_k=%4.2f$, $\\kappa_0=%4.2f$, $\\kappa_1=%s$. \n', Params.tau_k, Params.tau_kappa0, kappa1str);
    fprintf(FID, '}} \\end{minipage}');
    fclose(FID);

    % Figure 1: Life-cycle profiles, benchmark and optimal, for both productivity types (CKK2009 pg 37)
    figure_c=figure_c+1;
    fig=figure(figure_c);
    subplot(2,2,1); plot(Params.age,AgeConditionalStats_0.assets.ptype001.Mean,'b--',Params.age,AgeConditionalStats_opt.assets.ptype001.Mean,'b-',Params.age,AgeConditionalStats_0.assets.ptype002.Mean,'r--',Params.age,AgeConditionalStats_opt.assets.ptype002.Mean,'r-')
    title('Assets'); xlabel('Age'); legend('Low type, benchmark','Low type, optimal','High type, benchmark','High type, optimal','Location','northwest')
    subplot(2,2,2); plot(Params.age,AgeConditionalStats_0.hoursworked.ptype001.Mean,'b--',Params.age,AgeConditionalStats_opt.hoursworked.ptype001.Mean,'b-',Params.age,AgeConditionalStats_0.hoursworked.ptype002.Mean,'r--',Params.age,AgeConditionalStats_opt.hoursworked.ptype002.Mean,'r-')
    title('Hours worked'); xlabel('Age')
    subplot(2,2,3); plot(Params.age,AgeConditionalStats_0.consumption.ptype001.Mean,'b--',Params.age,AgeConditionalStats_opt.consumption.ptype001.Mean,'b-',Params.age,AgeConditionalStats_0.consumption.ptype002.Mean,'r--',Params.age,AgeConditionalStats_opt.consumption.ptype002.Mean,'r-')
    title('Consumption'); xlabel('Age')
    subplot(2,2,4); plot(Params.age,AgeConditionalStats_0.incometax.ptype001.Mean,'b--',Params.age,AgeConditionalStats_opt.incometax.ptype001.Mean,'b-',Params.age,AgeConditionalStats_0.incometax.ptype002.Mean,'r--',Params.age,AgeConditionalStats_opt.incometax.ptype002.Mean,'r-')
    title('Income taxes paid'); xlabel('Age')
    saveas(fig,['./SavedOutput/Graphs/',savename,'_Figure',num2str(figure_c),'.png'])

    Params_opt=Params;
    Policy_opt=Policy;
    save(['./SavedOutput/',savename,'_optimal.mat'],'p_eqm_opt','GeneralEqmConditions_opt','Params_opt','Stats_opt','Wcl_opt','CEV','Table2_pch','AgeConditionalStats_opt','Policy_opt')
elseif doPart(5)==1 || doPart(10)==1 % Table 3 and the labour grid test need the optimal-tax eqm
    load(['./SavedOutput/',savename,'_optimal.mat'],'p_eqm_opt','GeneralEqmConditions_opt','Params_opt','Stats_opt','Wcl_opt','CEV','Table2_pch','AgeConditionalStats_opt','Policy_opt')
end

%% doPart(5): Table 3, decomposition of the welfare gain (CKK2009 footnote 18)
% W(c,l) is expected lifetime utility at birth (eqn 26). CEV_C and CEV_L are defined by
%    W(c*,l0)=W(c0*(1+CEV_C),l0)   and   W(c*,l*)=W(c*(1+CEV_L),l0),   so that 1+CEV=(1+CEV_C)*(1+CEV_L).
% Everything is computed with ValueFnFromPolicy on the benchmark policy (l0 and k0'): consumption is residual from the
% budget constraint, so c0 is this policy at the benchmark prices/taxes (Params_0) and c* is this policy at the optimal
% prices/taxes (Params_opt). The (1+CEV) is a constant multiplying c in the return fn (Params.CEV).
% Level and distribution effects: CEV_CL=C*/C0-1 and 1+CEV_C=(1+CEV_CL)*(1+CEV_CD); for leisure, the level effect uses
% aggregate leisure, 1+CEV_LL=(Leisure*/Leisure0)^((1-gamma_c)/gamma_c) (consumption-equivalent of scaling leisure, for the
% non-separable utility), and 1+CEV_L=(1+CEV_LL)*(1+CEV_LD). "A similar decomposition applies to leisure" (fn 18) is not spelled out.
if doPart(5)==1
    fprintf('doPart(5): Table 3, decomposition of the welfare gain \n')
    W_0=@(CEV) CKK2009_WelfareFromPolicy(CEV,Policy_0,n_d,n_a,n_z,N_j,N_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_0,DiscountFactorParamNames,PTypeDistParamNames,vfoptions); % W(c0*(1+CEV),l0)
    W_opt=@(CEV) CKK2009_WelfareFromPolicy(CEV,Policy_0,n_d,n_a,n_z,N_j,N_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params_opt,DiscountFactorParamNames,PTypeDistParamNames,vfoptions); % W(c*(1+CEV),l0)

    % Checks: the benchmark policy at the benchmark prices gives V at birth
    W_c0l0=W_0(0);
    fprintf('Check: W(c0,l0) from ValueFnFromPolicy=%8.8f vs Wcl_0=%8.8f (relative difference %8.2e) \n', W_c0l0, Wcl_0, abs(W_c0l0-Wcl_0)/abs(Wcl_0))

    % Total CEV (eqn 27) is from doPart(4)
    % Consumption
    W_cstarl0=W_opt(0);
    CEV_C=fzero(@(x) W_0(x)-W_cstarl0, 0);
    CEV_CL=Stats_opt.C/Stats_0.C-1;
    CEV_CD=(1+CEV_C)/(1+CEV_CL)-1;
    % Leisure
    CEV_L=fzero(@(x) W_opt(x)-Wcl_opt, 0);
    CEV_LL=(Stats_opt.Leisure/Stats_0.Leisure)^((1-Params.gamma_c)/Params.gamma_c)-1;
    CEV_LD=(1+CEV_L)/(1+CEV_LL)-1;

    fprintf('Check: (1+CEV)-(1+CEV_C)*(1+CEV_L)=%8.2e (exact for the non-separable utility, which is homogeneous in c) \n', (1+CEV)-(1+CEV_C)*(1+CEV_L))

    Table3=100*[CEV; CEV_C; CEV_CL; CEV_CD; CEV_L; CEV_LL; CEV_LD];
    Table3_CKK2009=[1.33; 1.29; -1.63; 2.97; 0.04; 0.41; -0.37]; % CKK2009 Table 3
    Table3_rownames={'Total change','Consumption: Total','Consumption: Level','Consumption: Distribution','Leisure: Total','Leisure: Level','Leisure: Distribution'};
    fprintf('Table 3: Decomposition of Welfare (percent) \n')
    fprintf('%30s %12s %12s \n','','Replication','CKK2009')
    for rr=1:length(Table3_rownames)
        fprintf('%30s %12.2f %12.2f \n',Table3_rownames{rr},Table3(rr),Table3_CKK2009(rr))
    end

    FID = fopen(['./SavedOutput/LatexInputs/',savename,'_Table3.tex'], 'w');
    fprintf(FID, 'Decomposition of Welfare \\\\ \n');
    fprintf(FID, '\\begin{tabular*}{1.00\\textwidth}{@{\\extracolsep{\\fill}}l@{\\extracolsep{0pt}\\,}l@{\\extracolsep{\\fill}}r} \n \\hline \\hline \n');
    fprintf(FID, ' & & Replication \\\\ \\hline \n');
    fprintf(FID, ' \\multicolumn{2}{l}{Total change (in percent)} & %8.2f \\\\ \\hline \n', Table3(1));
    fprintf(FID, ' \\multirow{3}{*}{Consumption $\\left\\{\\rule[-15pt]{0pt}{30pt}\\right.$} & Total & %8.2f \\\\ \n', Table3(2));
    fprintf(FID, ' & Level & %8.2f \\\\ \n', Table3(3));
    fprintf(FID, ' & Distribution & %8.2f \\\\ \n', Table3(4));
    fprintf(FID, '\\hline \n');
    fprintf(FID, ' \\multirow{3}{*}{Leisure $\\left\\{\\rule[-15pt]{0pt}{30pt}\\right.$} & Total & %8.2f \\\\ \n', Table3(5));
    fprintf(FID, ' & Level & %8.2f \\\\ \n', Table3(6));
    fprintf(FID, ' & Distribution & %8.2f \\\\ \n', Table3(7));
    fprintf(FID, '\\hline \n \\end{tabular*} \n');
    fclose(FID);

    save(['./SavedOutput/',savename,'_Table3.mat'],'Table3','W_c0l0','W_cstarl0','CEV_C','CEV_CL','CEV_CD','CEV_L','CEV_LL','CEV_LD')
end


%% doPart(6): Check against CKK2009's own optimal tax search
% CKK2009 (GRIDTAX.F90) try one point on tau_kappa0 (0.23), five points on tau_kappa1 (6 to 8) and 11 points on tau_k (0.3 to 0.4),
% and EVALUATE.F90 loops over these, solving the general eqm at each point and picking the one with the highest welfare. This is
% done here as a check on the part-3 grid search: the grid is for the non-separable utility (there is none for separable).
% Same warm-start and resume logic as part 3.
if doPart(6)==1
    fprintf('doPart(6): check, CKK2009 55-point grid search \n')
    tau_kappa0_vec_CKK=0.23;
    tau_kappa1_vec_CKK=linspace(6,8,5);
    tau_k_vec_CKK=linspace(0.3,0.4,11);
    Params.taxsystem=2;
    GridWelfare_CKK=nan(length(tau_kappa0_vec_CKK),length(tau_kappa1_vec_CKK),length(tau_k_vec_CKK));
    GridCEV_CKK=nan(length(tau_kappa0_vec_CKK),length(tau_kappa1_vec_CKK),length(tau_k_vec_CKK));
    GridGEcondns_CKK=nan(length(tau_kappa0_vec_CKK),length(tau_kappa1_vec_CKK),length(tau_k_vec_CKK));
    GridTimes_CKK=nan(length(tau_kappa0_vec_CKK),length(tau_kappa1_vec_CKK),length(tau_k_vec_CKK));
    GridPrices_CKK=nan(length(tau_kappa0_vec_CKK),length(tau_kappa1_vec_CKK),length(tau_k_vec_CKK),length(GEPriceParamNames_reform));
    if exist(['./SavedOutput/',savename,'_gridcheck_progress.mat'],'file')
        temp=load(['./SavedOutput/',savename,'_gridcheck_progress.mat'],'GridWelfare_CKK','GridCEV_CKK','GridGEcondns_CKK','GridTimes_CKK','GridPrices_CKK');
        if isequal(size(temp.GridWelfare_CKK),size(GridWelfare_CKK))
            GridWelfare_CKK=temp.GridWelfare_CKK; GridCEV_CKK=temp.GridCEV_CKK; GridGEcondns_CKK=temp.GridGEcondns_CKK; GridTimes_CKK=temp.GridTimes_CKK; GridPrices_CKK=temp.GridPrices_CKK;
            fprintf('doPart(6): resuming, %i of %i grid points already done \n', sum(~isnan(GridWelfare_CKK(:))), numel(GridWelfare_CKK))
        end
    end
    for ii1=1:length(tau_kappa0_vec_CKK)
        Params.tau_kappa0=tau_kappa0_vec_CKK(ii1);
        for ii2=1:length(tau_kappa1_vec_CKK)
            Params.tau_kappa1=tau_kappa1_vec_CKK(ii2);
            for ii3=1:length(tau_k_vec_CKK)
                if ~isnan(GridWelfare_CKK(ii1,ii2,ii3))
                    continue % already done (resumed run)
                end
                Params.tau_k=tau_k_vec_CKK(ii3);
                % Warm start from the nearest already-solved neighbour, else the benchmark prices
                if ii3>1 && ~isnan(GridWelfare_CKK(ii1,ii2,ii3-1))
                    warmstart=shiftdim(GridPrices_CKK(ii1,ii2,ii3-1,:),3);
                elseif ii2>1 && ~isnan(GridWelfare_CKK(ii1,ii2-1,ii3))
                    warmstart=shiftdim(GridPrices_CKK(ii1,ii2-1,ii3,:),3);
                else
                    warmstart=nan(length(GEPriceParamNames_reform),1);
                    for pp=1:length(GEPriceParamNames_reform)
                        warmstart(pp)=p_eqm_0.(GEPriceParamNames_reform{pp}); % benchmark prices
                    end
                end
                for pp=1:length(GEPriceParamNames_reform)
                    Params.(GEPriceParamNames_reform{pp})=warmstart(pp);
                end
                fprintf('doPart(6): point [%i,%i,%i], tau_kappa0=%8.4f, tau_kappa1=%8.4f, tau_k=%8.4f \n', ii1, ii2, ii3, Params.tau_kappa0, Params.tau_kappa1, Params.tau_k)
                tic;
                [p_eqm,GeneralEqmConditions]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, N_i, [], pi_z, d_grid, a_grid, z_grid,jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns_reform, Params, DiscountFactorParamNames, AgeWeightsParamNames, PTypeDistParamNames, GEPriceParamNames_reform,heteroagentoptions_reform,simoptions,vfoptions);
                GridTimes_CKK(ii1,ii2,ii3)=toc;
                for pp=1:length(GEPriceParamNames_reform)
                    Params.(GEPriceParamNames_reform{pp})=p_eqm.(GEPriceParamNames_reform{pp});
                    GridPrices_CKK(ii1,ii2,ii3,pp)=p_eqm.(GEPriceParamNames_reform{pp});
                end
                GEcondnsnames=fieldnames(GeneralEqmConditions);
                GridGEcondns_CKK(ii1,ii2,ii3)=0;
                for gg=1:length(GEcondnsnames)
                    GridGEcondns_CKK(ii1,ii2,ii3)=GridGEcondns_CKK(ii1,ii2,ii3)+abs(GeneralEqmConditions.(GEcondnsnames{gg}));
                end
                [V, ~]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,N_i, d_grid, a_grid, z_grid, pi_z, ReturnFn, Params, DiscountFactorParamNames,vfoptions);
                GridWelfare_CKK(ii1,ii2,ii3)=sum(Params.(PTypeDistParamNames{1}).*[V.ptype001(1,1+floor(n_z/2),1);V.ptype002(1,1+floor(n_z/2),1)]);
                GridCEV_CKK(ii1,ii2,ii3)=(GridWelfare_CKK(ii1,ii2,ii3)/Wcl_0)^(1/(Params.gamma_c*(1-Params.gamma)))-1;
                fprintf('   welfare=%8.6f, CEV=%8.4f percent, sum(abs(GE conditions))=%8.2e, GE solve took %8.1f seconds \n', GridWelfare_CKK(ii1,ii2,ii3), 100*GridCEV_CKK(ii1,ii2,ii3), GridGEcondns_CKK(ii1,ii2,ii3), GridTimes_CKK(ii1,ii2,ii3))
                save(['./SavedOutput/',savename,'_gridcheck_progress.mat'],'GridWelfare_CKK','GridCEV_CKK','GridGEcondns_CKK','GridTimes_CKK','GridPrices_CKK')
            end
        end
    end
    GridWelfare_CKK_eqm=GridWelfare_CKK;
    GridWelfare_CKK_eqm(GridGEcondns_CKK>=1e-3)=-Inf; % only tax systems that have a general eqm are candidates
    [~,optindex]=max(GridWelfare_CKK_eqm(:));
    [opt1,opt2,opt3]=ind2sub(size(GridWelfare_CKK),optindex);
    gridoptimal_tau_vec_CKK=[tau_k_vec_CKK(opt3), tau_kappa0_vec_CKK(opt1), tau_kappa1_vec_CKK(opt2)]; % [tau_k, tau_kappa0, tau_kappa1]
    fprintf('CKK2009 grid search optimum: tau_k=%8.4f, tau_kappa0=%8.4f, tau_kappa1=%8.4f, CEV=%8.4f percent (CKK2009: 0.36, 0.23, 7.0, CEV 1.33) \n', gridoptimal_tau_vec_CKK, 100*GridCEV_CKK(optindex))
    if exist('gridoptimal_tau_vec','var') && exist('CEV','var') % only when parts 3 and 4 ran in this session
        fprintf('  part-3 grid optimum:       tau_k=%8.4f, tau_kappa0=%8.4f, tau_kappa1=%8.4f, CEV=%8.4f percent \n', gridoptimal_tau_vec, 100*CEV)
    end
    fprintf('GE solve times: first point (from benchmark prices) %8.1f seconds, warm-started mean %8.1f seconds, max %8.1f seconds; %i of %i points have sum(abs(GE conditions))>1e-3 \n', GridTimes_CKK(1,1,1), mean(GridTimes_CKK(GridTimes_CKK~=GridTimes_CKK(1,1,1)),'omitnan'), max(GridTimes_CKK(:)), sum(GridGEcondns_CKK(:)>1e-3), numel(GridGEcondns_CKK))
    fprintf('CEV (percent) on the CKK2009 grid, rows are tau_kappa1=[%s], columns are tau_k=[%s] \n', num2str(tau_kappa1_vec_CKK), num2str(tau_k_vec_CKK))
    disp(100*shiftdim(GridCEV_CKK(1,:,:),1))
    save(['./SavedOutput/',savename,'_gridcheck.mat'],'GridWelfare_CKK','GridCEV_CKK','GridGEcondns_CKK','GridTimes_CKK','GridPrices_CKK','gridoptimal_tau_vec_CKK','tau_kappa0_vec_CKK','tau_kappa1_vec_CKK','tau_k_vec_CKK')
elseif doPart(10)==1 % the labour grid test warm-starts from the eqm prices at CKK2009's optimum
    load(['./SavedOutput/',savename,'_gridcheck.mat'],'GridPrices_CKK','tau_kappa0_vec_CKK','tau_kappa1_vec_CKK','tau_k_vec_CKK')
end


%% Separable utility (CKK2009 Section VC, Table 5): parts 7-9
% Same model as parts 1-6 except: the period utility is separable, eqn (22), c^(1-sigma1)/(1-sigma1)+chi*(1-l)^(1-sigma2)/(1-sigma2),
% with a new discount factor, and the labor productivity process is re-estimated (footnote 31). G is recalibrated to G/Y=0.17 in the
% separable benchmark, and then held fixed in the tax reforms, as in the main model. Everything is stored under _sep names.
if any(doPart(7:9))
    Params_sep=Params_init; % benchmark taxes and the initial-guess prices
    % CKK2009, pg 43 (sigma1=2, sigma2=3, beta=0.972, chi=1.92), and Fortran PARAMS.F90 (beta_S=0.97172, sig1, sig2, chi)
    Params_sep.Model_AltUtilityFn=1;
    Params_sep.beta=0.97172;
    Params_sep.gamma_c=2; % sigma1, curvature on consumption
    Params_sep.gamma_l=3; % sigma2, curvature on leisure
    Params_sep.chi=1.92;
    Params_sep.gamma=0; % not used by the separable utility
    % CKK2009 footnote 31: (sigma_alpha^2, rho, sigma_z^2)=(0.19, 0.995, 0.0841); same in Fortran LABOR.F90
    Params_sep.sigmasq_alpha=0.19;
    Params_sep.sigma_alpha=sqrt(Params_sep.sigmasq_alpha);
    Params_sep.alpha_i=[exp(-Params_sep.sigma_alpha);exp(Params_sep.sigma_alpha)];
    Params_sep.rho_z=0.995;
    Params_sep.sigma_z=0.29; % sigma_z^2=0.0841 (innovation variance, same Fortran quirk as the main model)
    tauchenhusseyoptions.baseSigma=Params_sep.sigma_z;
    [z_grid_sep, pi_z_sep]=discretizeAR1_TauchenHussey(0,Params_sep.rho_z,Params_sep.sigma_z,n_z,tauchenhusseyoptions);
    z_grid_sep=exp(z_grid_sep);
    z_statdist_sep=ones(n_z,1)/n_z;
    for tt=1:10000
        z_statdist_sep=pi_z_sep'*z_statdist_sep;
    end
    z_grid_sep=z_grid_sep/sum(z_statdist_sep.*z_grid_sep); % normalize to mean one (Fortran LABOR.F90)
    fprintf('Separable utility: discretized log(z): unconditional variance %8.4f (continuous AR(1) has %8.4f) \n', sum(z_statdist_sep.*(log(z_grid_sep)-sum(z_statdist_sep.*log(z_grid_sep))).^2), Params_sep.sigma_z^2/(1-Params_sep.rho_z^2))
end

%% doPart(7): Benchmark (US tax system) general eqm, separable utility
if doPart(7)==1
    fprintf('doPart(7): Benchmark general eqm, separable utility \n')
    Params_sep.taxsystem=1;
    tic;
    [p_eqm_sep0,GeneralEqmConditions_sep0]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, N_i, [], pi_z_sep, d_grid, a_grid, z_grid_sep,jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params_sep, DiscountFactorParamNames, AgeWeightsParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions,simoptions,vfoptions);
    GEtime_sep0=toc;
    for pp=1:length(GEPriceParamNames)
        Params_sep.(GEPriceParamNames{pp})=p_eqm_sep0.(GEPriceParamNames{pp});
    end
    fprintf('Benchmark general eqm, separable utility, took %8.2f seconds \n',GEtime_sep0)
    disp(p_eqm_sep0)
    disp(GeneralEqmConditions_sep0)

    [V, Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,N_i, d_grid, a_grid, z_grid_sep, pi_z_sep, ReturnFn, Params_sep, DiscountFactorParamNames,vfoptions);
    StationaryDist=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,Policy,n_d,n_a,n_z,N_j,N_i,pi_z_sep,Params_sep, simoptions);
    AggVars=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate, Params_sep, n_d, n_a, n_z,N_j,N_i, d_grid, a_grid, z_grid_sep, simoptions);
    AggVarsExtra=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate_Extra, Params_sep, n_d, n_a, n_z,N_j,N_i, d_grid, a_grid, z_grid_sep, simoptions);
    Stats_sep0.AvgHoursWorked=AggVarsExtra.HoursWorked.Mean/(1-AggVars.MassRetired.Mean); % average hours of the working age
    Stats_sep0.N=AggVars.N.Mean;
    Stats_sep0.K=AggVars.K.Mean+AggVars.Tr.Mean;
    Stats_sep0.Y=Params_sep.A*(Stats_sep0.K^Params_sep.alpha)*(Stats_sep0.N^(1-Params_sep.alpha));
    Stats_sep0.C=AggVars.C.Mean;
    Wcl_sep0=sum(Params_sep.(PTypeDistParamNames{1}).*[V.ptype001(1,1+floor(n_z/2),1);V.ptype002(1,1+floor(n_z/2),1)]);
    fprintf('Benchmark, separable utility: K/Y=%8.4f, G/Y=%8.4f, r=%8.4f, average hours of working age=%8.4f, welfare=%8.6f \n', Stats_sep0.K/Stats_sep0.Y, Params_sep.G/Stats_sep0.Y, Params_sep.r, Stats_sep0.AvgHoursWorked, Wcl_sep0)

    fprintf('Following are to check that max value of grid on assets is large enough: \n')
    fprintf('  Number of points that choose the max assets is %i for PType 1 and %i for PType 2 \n', sum(sum(sum(Policy.ptype001(2,:,:,:)==n_a))), sum(sum(sum(Policy.ptype002(2,:,:,:)==n_a))) )
    fprintf('  Mass of agents on top 50  asset points is %8.12f for PType 1 and %8.12f for PType 2 \n', sum(sum(sum(StationaryDist.ptype001(end-49:end,:,:)))), sum(sum(sum(StationaryDist.ptype002(end-49:end,:,:)))) )

    Params_sep0=Params_sep;
    Policy_sep0=Policy;
    save('./SavedOutput/CKK2009sep_benchmark.mat','p_eqm_sep0','GeneralEqmConditions_sep0','GEtime_sep0','Params_sep0','Stats_sep0','Wcl_sep0','Policy_sep0')
elseif any(doPart(8:9)) % later parts need the separable benchmark
    load('./SavedOutput/CKK2009sep_benchmark.mat','p_eqm_sep0','GeneralEqmConditions_sep0','GEtime_sep0','Params_sep0','Stats_sep0','Wcl_sep0','Policy_sep0')
    for pp=1:length(GEPriceParamNames)
        Params_sep.(GEPriceParamNames{pp})=p_eqm_sep0.(GEPriceParamNames{pp});
    end
end
% From here on G is fixed at its separable-benchmark level

%% doPart(8): Optimal tax search, separable utility
% Same grid sizes and steps as part 3 (9x11x15=1485 points), recentred on CKK2009's separable optimum (tau_k=0.21, tau_kappa0=0.34,
% tau_kappa1 approx 18, pg 43). tau_k is placed a little above centre, as the part-3 optimum came out above CKK2009's (0.42 vs 0.36).
% Same loop order, warm starts and resume as part 3.
% The argmax is over welfare; the CEV (which needs a root-find with the separable utility) is computed only at the optimum, in part 9.
tau_kappa0_vec_sep=0.26:0.02:0.42; % 9 values, centred on 0.34
tau_kappa1_vec_sep=[2:2:20,Inf]; % as part 3; contains 18, and Inf is the flat-tax limit
tau_k_vec_sep=0.08:0.02:0.36; % 15 values
if doPart(8)==1
    fprintf('doPart(8): optimal tax search, separable utility, on a %i x %i x %i grid over (tau_kappa0, tau_kappa1, tau_k) \n', length(tau_kappa0_vec_sep), length(tau_kappa1_vec_sep), length(tau_k_vec_sep))
    Params_sep.taxsystem=2;
    GridWelfare_sep=nan(length(tau_kappa0_vec_sep),length(tau_kappa1_vec_sep),length(tau_k_vec_sep));
    GridGEcondns_sep=nan(length(tau_kappa0_vec_sep),length(tau_kappa1_vec_sep),length(tau_k_vec_sep));
    GridTimes_sep=nan(length(tau_kappa0_vec_sep),length(tau_kappa1_vec_sep),length(tau_k_vec_sep));
    GridPrices_sep=nan(length(tau_kappa0_vec_sep),length(tau_kappa1_vec_sep),length(tau_k_vec_sep),length(GEPriceParamNames_reform));
    if exist('./SavedOutput/CKK2009sep_gridsearch_progress.mat','file')
        temp=load('./SavedOutput/CKK2009sep_gridsearch_progress.mat','GridWelfare_sep','GridGEcondns_sep','GridTimes_sep','GridPrices_sep');
        GridWelfare_sep=temp.GridWelfare_sep; GridGEcondns_sep=temp.GridGEcondns_sep; GridTimes_sep=temp.GridTimes_sep; GridPrices_sep=temp.GridPrices_sep;
        fprintf('doPart(8): resuming, %i of %i grid points already done \n', sum(~isnan(GridWelfare_sep(:))), numel(GridWelfare_sep))
    end
    for ii1=1:length(tau_kappa0_vec_sep)
        Params_sep.tau_kappa0=tau_kappa0_vec_sep(ii1);
        for ii2=1:length(tau_kappa1_vec_sep)
            Params_sep.tau_kappa1=tau_kappa1_vec_sep(ii2);
            for ii3=1:length(tau_k_vec_sep)
                if ~isnan(GridWelfare_sep(ii1,ii2,ii3))
                    continue % already done (resumed run)
                end
                Params_sep.tau_k=tau_k_vec_sep(ii3);
                % Warm start from the nearest already-solved neighbour that had a general eqm, else the separable benchmark prices
                if ii3>1 && GridGEcondns_sep(ii1,ii2,ii3-1)<1e-3
                    warmstart=shiftdim(GridPrices_sep(ii1,ii2,ii3-1,:),3);
                elseif ii2>1 && GridGEcondns_sep(ii1,ii2-1,ii3)<1e-3
                    warmstart=shiftdim(GridPrices_sep(ii1,ii2-1,ii3,:),3);
                elseif ii1>1 && GridGEcondns_sep(ii1-1,ii2,ii3)<1e-3
                    warmstart=shiftdim(GridPrices_sep(ii1-1,ii2,ii3,:),3);
                else
                    warmstart=nan(length(GEPriceParamNames_reform),1);
                    for pp=1:length(GEPriceParamNames_reform)
                        warmstart(pp)=p_eqm_sep0.(GEPriceParamNames_reform{pp}); % separable benchmark prices
                    end
                end
                for pp=1:length(GEPriceParamNames_reform)
                    Params_sep.(GEPriceParamNames_reform{pp})=warmstart(pp);
                end
                fprintf('doPart(8): point [%i,%i,%i], tau_kappa0=%8.4f, tau_kappa1=%8.4f, tau_k=%8.4f \n', ii1, ii2, ii3, Params_sep.tau_kappa0, Params_sep.tau_kappa1, Params_sep.tau_k)
                tic;
                [p_eqm,GeneralEqmConditions]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, N_i, [], pi_z_sep, d_grid, a_grid, z_grid_sep,jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns_reform, Params_sep, DiscountFactorParamNames, AgeWeightsParamNames, PTypeDistParamNames, GEPriceParamNames_reform,heteroagentoptions_reform,simoptions,vfoptions);
                GridTimes_sep(ii1,ii2,ii3)=toc;
                for pp=1:length(GEPriceParamNames_reform)
                    Params_sep.(GEPriceParamNames_reform{pp})=p_eqm.(GEPriceParamNames_reform{pp});
                    GridPrices_sep(ii1,ii2,ii3,pp)=p_eqm.(GEPriceParamNames_reform{pp});
                end
                GEcondnsnames=fieldnames(GeneralEqmConditions);
                GridGEcondns_sep(ii1,ii2,ii3)=0;
                for gg=1:length(GEcondnsnames)
                    GridGEcondns_sep(ii1,ii2,ii3)=GridGEcondns_sep(ii1,ii2,ii3)+abs(GeneralEqmConditions.(GEcondnsnames{gg}));
                end
                [V, ~]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,N_i, d_grid, a_grid, z_grid_sep, pi_z_sep, ReturnFn, Params_sep, DiscountFactorParamNames,vfoptions);
                GridWelfare_sep(ii1,ii2,ii3)=sum(Params_sep.(PTypeDistParamNames{1}).*[V.ptype001(1,1+floor(n_z/2),1);V.ptype002(1,1+floor(n_z/2),1)]);
                fprintf('   welfare=%8.6f (benchmark %8.6f), sum(abs(GE conditions))=%8.2e, GE solve took %8.1f seconds \n', GridWelfare_sep(ii1,ii2,ii3), Wcl_sep0, GridGEcondns_sep(ii1,ii2,ii3), GridTimes_sep(ii1,ii2,ii3))
                save('./SavedOutput/CKK2009sep_gridsearch_progress.mat','GridWelfare_sep','GridGEcondns_sep','GridTimes_sep','GridPrices_sep','tau_kappa0_vec_sep','tau_kappa1_vec_sep','tau_k_vec_sep')
            end
        end
    end
    GridHasEqm_sep=(GridGEcondns_sep<1e-3);
    fprintf('%i of %i grid points have no general eqm (sum(abs(GE conditions))>1e-3) \n', sum(~GridHasEqm_sep(:)), numel(GridHasEqm_sep))
    GridWelfare_sep_eqm=GridWelfare_sep;
    GridWelfare_sep_eqm(~GridHasEqm_sep)=-Inf;
    [~,optindex]=max(GridWelfare_sep_eqm(:));
    [opt1,opt2,opt3]=ind2sub(size(GridWelfare_sep),optindex);
    gridoptimal_tau_vec_sep=[tau_k_vec_sep(opt3), tau_kappa0_vec_sep(opt1), tau_kappa1_vec_sep(opt2)]; % [tau_k, tau_kappa0, tau_kappa1]
    gridoptimal_prices_sep=shiftdim(GridPrices_sep(opt1,opt2,opt3,:),3); % in the order of GEPriceParamNames_reform
    fprintf('Grid search optimum, separable utility: tau_k=%8.4f, tau_kappa0=%8.4f, tau_kappa1=%8.4f (CKK2009: 0.21, 0.34, approx 18) \n', gridoptimal_tau_vec_sep)
    if any([opt1,opt2,opt3]==1) || opt1==length(tau_kappa0_vec_sep) || (opt2==length(tau_kappa1_vec_sep) && isfinite(tau_kappa1_vec_sep(end))) || opt3==length(tau_k_vec_sep) % tau_kappa1=Inf is the limit, not an edge
        fprintf('WARNING: the grid optimum is on the edge of the grid; extend the grid \n')
    end
    fprintf('GE solve times: mean %8.1f seconds, max %8.1f seconds \n', mean(GridTimes_sep(:),'omitnan'), max(GridTimes_sep(:)))
    for ii1=1:length(tau_kappa0_vec_sep)
        fprintf('Welfare relative to benchmark (W/W0-1, percent; W is negative so positive is a gain) for tau_kappa0=%8.4f, rows are tau_kappa1=[%s], columns are tau_k=[%s] \n', tau_kappa0_vec_sep(ii1), num2str(tau_kappa1_vec_sep), num2str(tau_k_vec_sep))
        temp=-100*(shiftdim(GridWelfare_sep(ii1,:,:),1)/Wcl_sep0-1);
        temp(~shiftdim(GridHasEqm_sep(ii1,:,:),1))=NaN; % NaN = no general eqm at this tax system
        disp(temp)
    end
    save('./SavedOutput/CKK2009sep_gridsearch.mat','GridWelfare_sep','GridGEcondns_sep','GridHasEqm_sep','GridTimes_sep','GridPrices_sep','gridoptimal_tau_vec_sep','gridoptimal_prices_sep','tau_kappa0_vec_sep','tau_kappa1_vec_sep','tau_k_vec_sep')
elseif doPart(9)==1 % part 9 needs the optimal taxes
    load('./SavedOutput/CKK2009sep_gridsearch.mat','gridoptimal_tau_vec_sep','gridoptimal_prices_sep')
end

%% doPart(9): General eqm at the optimal tax system, separable utility, Table 5
if doPart(9)==1
    fprintf('doPart(9): general eqm at the optimal tax system, separable utility \n')
    Params_sep.taxsystem=2;
    Params_sep.tau_k=gridoptimal_tau_vec_sep(1);
    Params_sep.tau_kappa0=gridoptimal_tau_vec_sep(2);
    Params_sep.tau_kappa1=gridoptimal_tau_vec_sep(3);
    for pp=1:length(GEPriceParamNames_reform)
        Params_sep.(GEPriceParamNames_reform{pp})=gridoptimal_prices_sep(pp);
    end
    % Re-solve the general eqm at the optimal taxes (starting from the grid-search eqm prices, so this is quick; just a double-check)
    [p_eqm_sepopt,GeneralEqmConditions_sepopt]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, N_i, [], pi_z_sep, d_grid, a_grid, z_grid_sep,jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns_reform, Params_sep, DiscountFactorParamNames, AgeWeightsParamNames, PTypeDistParamNames, GEPriceParamNames_reform,heteroagentoptions_reform,simoptions,vfoptions);
    for pp=1:length(GEPriceParamNames_reform)
        Params_sep.(GEPriceParamNames_reform{pp})=p_eqm_sepopt.(GEPriceParamNames_reform{pp});
    end
    disp(p_eqm_sepopt)
    disp(GeneralEqmConditions_sepopt)

    [V, Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,N_i, d_grid, a_grid, z_grid_sep, pi_z_sep, ReturnFn, Params_sep, DiscountFactorParamNames,vfoptions);
    StationaryDist=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,Policy,n_d,n_a,n_z,N_j,N_i,pi_z_sep,Params_sep, simoptions);
    AggVars=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate, Params_sep, n_d, n_a, n_z,N_j,N_i, d_grid, a_grid, z_grid_sep, simoptions);
    AggVarsExtra=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate_Extra, Params_sep, n_d, n_a, n_z,N_j,N_i, d_grid, a_grid, z_grid_sep, simoptions);
    Stats_sepopt.AvgHoursWorked=AggVarsExtra.HoursWorked.Mean/(1-AggVars.MassRetired.Mean); % average hours of the working age
    Stats_sepopt.N=AggVars.N.Mean;
    Stats_sepopt.K=AggVars.K.Mean+AggVars.Tr.Mean;
    Stats_sepopt.Y=Params_sep.A*(Stats_sepopt.K^Params_sep.alpha)*(Stats_sepopt.N^(1-Params_sep.alpha));
    Stats_sepopt.C=AggVars.C.Mean;
    Wcl_sepopt=sum(Params_sep.(PTypeDistParamNames{1}).*[V.ptype001(1,1+floor(n_z/2),1); V.ptype002(1,1+floor(n_z/2),1)]);

    % CEV, eqn (27). The separable utility is not homogeneous in c, so there is no closed form: solve W(c0*(1+CEV),l0)=W(c*,l*)
    % with ValueFnFromPolicy on the separable benchmark policy (Params.CEV multiplies consumption by (1+CEV) in the return fn)
    CEV_sep=fzero(@(x) CKK2009_WelfareFromPolicy(x,Policy_sep0,n_d,n_a,n_z,N_j,N_i,d_grid,a_grid,z_grid_sep,pi_z_sep,ReturnFn,Params_sep0,DiscountFactorParamNames,PTypeDistParamNames,vfoptions)-Wcl_sepopt, 0);
    W_c0l0_sep=CKK2009_WelfareFromPolicy(0,Policy_sep0,n_d,n_a,n_z,N_j,N_i,d_grid,a_grid,z_grid_sep,pi_z_sep,ReturnFn,Params_sep0,DiscountFactorParamNames,PTypeDistParamNames,vfoptions);
    fprintf('Check: W(c0,l0) from ValueFnFromPolicy=%8.8f vs Wcl_sep0=%8.8f (relative difference %8.2e) \n', W_c0l0_sep, Wcl_sep0, abs(W_c0l0_sep-Wcl_sep0)/abs(Wcl_sep0))

    fprintf('Following are to check that max value of grid on assets is large enough: \n')
    fprintf('  Number of points that choose the max assets is %i for PType 1 and %i for PType 2 \n', sum(sum(sum(Policy.ptype001(2,:,:,:)==n_a))), sum(sum(sum(Policy.ptype002(2,:,:,:)==n_a))) )
    fprintf('  Mass of agents on top 50  asset points is %8.12f for PType 1 and %8.12f for PType 2 \n', sum(sum(sum(StationaryDist.ptype001(end-49:end,:,:)))), sum(sum(sum(StationaryDist.ptype002(end-49:end,:,:)))) )

    % Table 5: percentage changes from the separable benchmark
    Table5_pch=100*[(Stats_sepopt.AvgHoursWorked-Stats_sep0.AvgHoursWorked)/Stats_sep0.AvgHoursWorked;...
        (Stats_sepopt.N-Stats_sep0.N)/Stats_sep0.N;...
        (Stats_sepopt.K-Stats_sep0.K)/Stats_sep0.K;...
        (Stats_sepopt.Y-Stats_sep0.Y)/Stats_sep0.Y;...
        (Stats_sepopt.C-Stats_sep0.C)/Stats_sep0.C;...
        CEV_sep];
    Table5_CKK2009=[-2.70; -2.14; -7.44; -4.08; -3.75; 3.4]; % CKK2009 Table 5 (CEV is given to one decimal, and labelled ECV)
    Table5_rownames={'Average Hours Worked','Total Labor Supply, N','Capital Stock, K','Output, Y','Aggregate Consumption, C','CEV'};
    fprintf('Optimal tax system, separable utility: tau_k=%8.4f, tau_kappa0=%8.4f, tau_kappa1=%8.4f, deduction=%8.4f (=%6.3f of GDP per capita) (CKK2009: 0.21, 0.34, approx 18; deduction $10,800) \n', Params_sep.tau_k, Params_sep.tau_kappa0, Params_sep.tau_kappa1, Params_sep.taxdeduction, Params_sep.taxdeduction/Stats_sepopt.Y)
    fprintf('Table5: Changes in Aggregate Variables in the Optimal Tax System, separable utility (percent) \n')
    fprintf('%30s %12s %12s \n','Variable','Replication','CKK2009')
    for rr=1:length(Table5_rownames)
        fprintf('%30s %12.2f %12.2f \n',Table5_rownames{rr},Table5_pch(rr),Table5_CKK2009(rr))
    end

    FID = fopen('./SavedOutput/LatexInputs/CKK2009sep_Table5.tex', 'w');
    fprintf(FID, 'Changes in Aggregate Variables in the Optimal Tax System, Separable Utility \\\\ \n');
    fprintf(FID, '\\begin{tabular*}{1.00\\textwidth}{@{\\extracolsep{\\fill}}lc} \n \\hline \\hline \n');
    fprintf(FID, ' Variable & Change in percent \\\\ \\hline \n');
    for rr=1:length(Table5_rownames)
        fprintf(FID, ' %s & %8.2f \\\\ \n',Table5_rownames{rr},Table5_pch(rr));
    end
    fprintf(FID, '\\hline \n \\end{tabular*} \n');
    fprintf(FID, '\\begin{minipage}[t]{1.00\\textwidth}{\\baselineskip=.5\\baselineskip \\vspace{.3cm} \\footnotesize{ \n');
    if isinf(Params_sep.tau_kappa1)
        kappa1str='\infty';
    else
        kappa1str=sprintf('%4.1f',Params_sep.tau_kappa1);
    end
    fprintf(FID, 'Note: Optimal tax system $\\tau_k=%4.2f$, $\\kappa_0=%4.2f$, $\\kappa_1=%s$. \n', Params_sep.tau_k, Params_sep.tau_kappa0, kappa1str);
    fprintf(FID, '}} \\end{minipage}');
    fclose(FID);

    Params_sepopt=Params_sep;
    Policy_sepopt=Policy;
    save('./SavedOutput/CKK2009sep_optimal.mat','p_eqm_sepopt','GeneralEqmConditions_sepopt','Params_sepopt','Stats_sepopt','Wcl_sepopt','CEV_sep','Table5_pch','Policy_sepopt')
end


%% doPart(10): Labour grid test
% The replication's largest deviation from CKK2009 is in hours (Table 2: +0.78 percent, CKK2009 -0.56) and so in leisure (Table 3).
% The write-up attributes this to the labour grid: CKK2009's Fortran has 66 points on [0,0.99] (PARAMS.F90 nl=66), this replication
% 200. Test: redo Table 2 with the 66-point grid (benchmark general eqm and reform general eqm both re-solved), at two tax systems:
% the part-3 optimum, and CKK2009's optimum (tau_k=0.36, tau_kappa0=0.23, tau_kappa1=7), where the n_l=200 eqm is also re-solved here
% (part 6 saved only its prices). If the grid is the cause, hours with n_l=66 should move towards CKK2009's -0.56.
% Each n_l=66 general eqm is warm-started from the n_l=200 prices of the same tax system. G is from the benchmark of the same n_l.
if doPart(10)==1
    fprintf('doPart(10): labour grid test, Table 2 with n_l=66 (CKK2009 Fortran) and n_l=200 \n')
    l_grid_66=linspace(0,0.99,66)'; % CKK2009 Fortran GRID.F90: nl=66 equally spaced points on [0,maxl], maxl=0.99
    TaxSystems_10=[gridoptimal_tau_vec; 0.36, 0.23, 7]; % rows are [tau_k, tau_kappa0, tau_kappa1]: part-3 optimum, CKK2009 optimum
    ii2_CKK=find(tau_kappa1_vec_CKK==7);
    ii3_CKK=find(abs(tau_k_vec_CKK-0.36)<1e-8);
    WarmStart_10=[reshape(gridoptimal_prices,1,[]); reshape(GridPrices_CKK(1,ii2_CKK,ii3_CKK,:),1,[])]; % in the order of GEPriceParamNames_reform
    Table2_labourgrid=nan(6,4); % columns: part-3 optimum n_l=200, part-3 optimum n_l=66, CKK2009 optimum n_l=200, CKK2009 optimum n_l=66
    AvgHours_labourgrid=nan(3,2); % rows: benchmark, part-3 optimum, CKK2009 optimum; columns: n_l=200, n_l=66
    for nn=1:2
        if nn==1
            n_d_10=n_d;
            d_grid_10=d_grid;
            Params_10_0=Params_0;
            Stats_10_0=Stats_0;
            Wcl_10_0=Wcl_0;
        else
            n_d_10=length(l_grid_66);
            d_grid_10=l_grid_66;
            % Benchmark general eqm with the 66-point labour grid
            Params_10_0=Params_0; % benchmark taxes, warm start from the n_l=200 benchmark prices
            tic;
            [p_eqm_10_0,GeneralEqmConditions_10_0]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d_10, n_a, n_z, N_j, N_i, [], pi_z, d_grid_10, a_grid, z_grid,jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params_10_0, DiscountFactorParamNames, AgeWeightsParamNames, PTypeDistParamNames, GEPriceParamNames,heteroagentoptions,simoptions,vfoptions);
            fprintf('Benchmark general eqm with n_l=66 took %8.1f seconds \n', toc)
            for pp=1:length(GEPriceParamNames)
                Params_10_0.(GEPriceParamNames{pp})=p_eqm_10_0.(GEPriceParamNames{pp});
            end
            disp(p_eqm_10_0)
            disp(GeneralEqmConditions_10_0)
            [V, Policy]=ValueFnIter_Case1_FHorz_PType(n_d_10,n_a,n_z,N_j,N_i, d_grid_10, a_grid, z_grid, pi_z, ReturnFn, Params_10_0, DiscountFactorParamNames,vfoptions);
            StationaryDist=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,Policy,n_d_10,n_a,n_z,N_j,N_i,pi_z,Params_10_0, simoptions);
            AggVars=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate, Params_10_0, n_d_10, n_a, n_z,N_j,N_i, d_grid_10, a_grid, z_grid, simoptions);
            AggVarsExtra=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate_Extra, Params_10_0, n_d_10, n_a, n_z,N_j,N_i, d_grid_10, a_grid, z_grid, simoptions);
            Stats_10_0.AvgHoursWorked=AggVarsExtra.HoursWorked.Mean/(1-AggVars.MassRetired.Mean);
            Stats_10_0.N=AggVars.N.Mean;
            Stats_10_0.K=AggVars.K.Mean+AggVars.Tr.Mean;
            Stats_10_0.Y=Params_10_0.A*(Stats_10_0.K^Params_10_0.alpha)*(Stats_10_0.N^(1-Params_10_0.alpha));
            Stats_10_0.C=AggVars.C.Mean;
            Wcl_10_0=sum(Params_10_0.(PTypeDistParamNames{1}).*[V.ptype001(1,1+floor(n_z/2),1);V.ptype002(1,1+floor(n_z/2),1)]);
            fprintf('Benchmark with n_l=66: K/Y=%8.4f, average hours of working age=%8.4f (n_l=200: K/Y=%8.4f, hours=%8.4f) \n', Stats_10_0.K/Stats_10_0.Y, Stats_10_0.AvgHoursWorked, Stats_0.K/Stats_0.Y, Stats_0.AvgHoursWorked)
        end
        AvgHours_labourgrid(1,nn)=Stats_10_0.AvgHoursWorked;
        for cc=1:2
            if nn==1 && cc==1
                Table2_labourgrid(:,1)=Table2_pch; % part-3 optimum with n_l=200 is part 4
                AvgHours_labourgrid(2,1)=Stats_opt.AvgHoursWorked;
                continue
            end
            Params_10=Params_10_0; % G is that of the benchmark with the same labour grid
            Params_10.taxsystem=2;
            Params_10.tau_k=TaxSystems_10(cc,1);
            Params_10.tau_kappa0=TaxSystems_10(cc,2);
            Params_10.tau_kappa1=TaxSystems_10(cc,3);
            for pp=1:length(GEPriceParamNames_reform)
                Params_10.(GEPriceParamNames_reform{pp})=WarmStart_10(cc,pp);
            end
            fprintf('doPart(10): n_l=%i, tau_k=%8.4f, tau_kappa0=%8.4f, tau_kappa1=%8.4f \n', n_d_10, Params_10.tau_k, Params_10.tau_kappa0, Params_10.tau_kappa1)
            tic;
            [p_eqm_10,GeneralEqmConditions_10]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d_10, n_a, n_z, N_j, N_i, [], pi_z, d_grid_10, a_grid, z_grid,jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns_reform, Params_10, DiscountFactorParamNames, AgeWeightsParamNames, PTypeDistParamNames, GEPriceParamNames_reform,heteroagentoptions_reform,simoptions,vfoptions);
            fprintf('   general eqm took %8.1f seconds \n', toc)
            for pp=1:length(GEPriceParamNames_reform)
                Params_10.(GEPriceParamNames_reform{pp})=p_eqm_10.(GEPriceParamNames_reform{pp});
            end
            disp(p_eqm_10)
            disp(GeneralEqmConditions_10)
            [V, Policy]=ValueFnIter_Case1_FHorz_PType(n_d_10,n_a,n_z,N_j,N_i, d_grid_10, a_grid, z_grid, pi_z, ReturnFn, Params_10, DiscountFactorParamNames,vfoptions);
            StationaryDist=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,Policy,n_d_10,n_a,n_z,N_j,N_i,pi_z,Params_10, simoptions);
            AggVars=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate, Params_10, n_d_10, n_a, n_z,N_j,N_i, d_grid_10, a_grid, z_grid, simoptions);
            AggVarsExtra=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate_Extra, Params_10, n_d_10, n_a, n_z,N_j,N_i, d_grid_10, a_grid, z_grid, simoptions);
            Stats_10.AvgHoursWorked=AggVarsExtra.HoursWorked.Mean/(1-AggVars.MassRetired.Mean);
            Stats_10.N=AggVars.N.Mean;
            Stats_10.K=AggVars.K.Mean+AggVars.Tr.Mean;
            Stats_10.Y=Params_10.A*(Stats_10.K^Params_10.alpha)*(Stats_10.N^(1-Params_10.alpha));
            Stats_10.C=AggVars.C.Mean;
            Wcl_10=sum(Params_10.(PTypeDistParamNames{1}).*[V.ptype001(1,1+floor(n_z/2),1);V.ptype002(1,1+floor(n_z/2),1)]);
            CEV_10=(Wcl_10/Wcl_10_0)^(1/(Params_10.gamma_c*(1-Params_10.gamma)))-1;
            Table2_labourgrid(:,nn+2*(cc-1))=100*[(Stats_10.AvgHoursWorked-Stats_10_0.AvgHoursWorked)/Stats_10_0.AvgHoursWorked;...
                (Stats_10.N-Stats_10_0.N)/Stats_10_0.N;...
                (Stats_10.K-Stats_10_0.K)/Stats_10_0.K;...
                (Stats_10.Y-Stats_10_0.Y)/Stats_10_0.Y;...
                (Stats_10.C-Stats_10_0.C)/Stats_10_0.C;...
                CEV_10];
            AvgHours_labourgrid(1+cc,nn)=Stats_10.AvgHoursWorked;
        end
    end
    Table2_rownames={'Average Hours Worked','Total Labor Supply, N','Capital Stock, K','Output, Y','Aggregate Consumption, C','CEV'};
    Table2_CKK2009=[-0.56; -0.11; -6.64; -2.51; -1.63; 1.33]; % CKK2009 Table 2
    fprintf('Labour grid test: Table 2 (percent changes from the benchmark with the same labour grid) \n')
    fprintf('%30s %14s %14s %14s %14s %12s \n','','part-3 opt','part-3 opt','CKK2009 opt','CKK2009 opt','')
    fprintf('%30s %14s %14s %14s %14s %12s \n','Variable','n_l=200','n_l=66','n_l=200','n_l=66','CKK2009')
    for rr=1:length(Table2_rownames)
        fprintf('%30s %14.2f %14.2f %14.2f %14.2f %12.2f \n',Table2_rownames{rr},Table2_labourgrid(rr,:),Table2_CKK2009(rr))
    end
    fprintf('Average hours of working age (levels), rows are benchmark, part-3 optimum, CKK2009 optimum; columns are n_l=200, n_l=66 \n')
    disp(AvgHours_labourgrid)

    % No original of this table in the paper, so it includes CKK2009's Table 2 numbers for comparison
    FID = fopen('./SavedOutput/LatexInputs/CKK2009_LabourGrid.tex', 'w');
    fprintf(FID, 'Table 2 at Two Tax Systems and Two Labor Grids \\\\ \n');
    fprintf(FID, '\\begin{tabular*}{1.00\\textwidth}{@{\\extracolsep{\\fill}}lccccc} \n \\hline \\hline \n');
    fprintf(FID, ' & \\multicolumn{2}{c}{Replication optimum} & \\multicolumn{2}{c}{CKK2009 optimum} & \\\\ \n');
    fprintf(FID, ' Variable & $n_l=200$ & $n_l=66$ & $n_l=200$ & $n_l=66$ & CKK2009 \\\\ \\hline \n');
    for rr=1:length(Table2_rownames)
        fprintf(FID, ' %s & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f \\\\ \n',Table2_rownames{rr},Table2_labourgrid(rr,:),Table2_CKK2009(rr));
    end
    fprintf(FID, '\\hline \n \\end{tabular*} \n');
    fprintf(FID, '\\begin{minipage}[t]{1.00\\textwidth}{\\baselineskip=.5\\baselineskip \\vspace{.3cm} \\footnotesize{ \n');
    if isinf(TaxSystems_10(1,3))
        kappa1str='\infty';
    else
        kappa1str=sprintf('%4.1f',TaxSystems_10(1,3));
    end
    fprintf(FID, 'Note: Percent changes from the benchmark solved with the same labor grid. Replication optimum $\\tau_k=%4.2f$, $\\kappa_0=%4.2f$, $\\kappa_1=%s$; CKK2009 optimum $\\tau_k=0.36$, $\\kappa_0=0.23$, $\\kappa_1=7$. $n_l$ is the number of points on the labor grid (CKK2009 use 66). \n', TaxSystems_10(1,1), TaxSystems_10(1,2), kappa1str);
    fprintf(FID, '}} \\end{minipage}');
    fclose(FID);

    save('./SavedOutput/CKK2009_labourgrid.mat','Table2_labourgrid','AvgHours_labourgrid','TaxSystems_10')
end


%% doPart(11): Table 6, government debt and the optimal tax system (CKK2009 Section VC, pgs 46-47)
% Government debt B is calibrated in a benchmark general eqm (benchmark tax system) so that B/Y equals each ratio in Table 6
% (B is a general eqm price there, with G/Y=0.17 as in part 2), and then B and G are held fixed in the tax reforms. Parameters are
% not recalibrated. Following footnote 38, the tax search is over a flat capital income tax tau_k and a flat labor income tax
% tau_l (=tau_kappa0) above a deduction d_l, i.e. tau_kappa1=Inf, with the deduction balancing the budget as in part 3.
% Debt enters the government budget and asset market clearing (the paper gives no equations; these are the standard steady-state ones
% with population growth n): per-capita debt b satisfies (1+n)b=(1+r)b+G-T, so the budget is G+(r-n)B=T, and household assets K+Tr
% are the capital stock plus the debt, so firms use K+Tr-B.
% The tau_k grid runs from CKK2009's optimum for each debt level -0.14 to +0.26, the tau_l grid is common. Resumable: progress (debt benchmarks and
% grid points) is saved after every general eqm. Each grid point is warm-started from its nearest solved neighbour, else that debt level's benchmark.
if doPart(11)==1
    fprintf('doPart(11): Table 6, government debt and the optimal tax system \n')
    DebtGDP_vec=[-1.00,-0.20,0.00,0.20,1.00]; % CKK2009 Table 6
    tau_k_centre_debt=[0.24,0.39,0.43,0.43,0.55]; % CKK2009 Table 6 optimal tau_k, the centre of each tau_k grid
    tau_kappa0_vec_debt=0.14:0.02:0.28; % tau_l, 8 values (CKK2009 Table 6: 20-21 percent at every debt level)
    tau_k_vec_debt=tau_k_centre_debt'+(-0.14:0.02:0.26); % 5x21, row dd is the tau_k grid for debt level dd (extends further above CKK2009's optimum than below it, because the replication's optimal tau_k is above theirs)
    % General eqm conditions with government debt B
    GeneralEqmEqns_debt.CapitalMarket = @(r,K,Tr,B,N,A,alpha,delta) r-(A*(alpha)*((K+Tr-B)^(alpha-1))*(N^(1-alpha))-delta);
    GeneralEqmEqns_debt.LaborMarket = @(w,K,Tr,B,N,A,alpha) w-(A*(1-alpha)*((K+Tr-B)^(alpha))*(N^(-alpha)));
    GeneralEqmEqns_debt.GovSizeTarget = @(G,K,Tr,B,N,GdivYtarget,A,alpha) G-GdivYtarget*(A*((K+Tr-B)^(alpha))*(N^(1-alpha)));
    GeneralEqmEqns_debt.SSbalance = @(SS,MassRetired,SSrevenue) SS*MassRetired-SSrevenue;
    GeneralEqmEqns_debt.ybarTarget = @(ybar,K,Tr,B,N,ybardivYtarget,A,alpha) ybar-ybardivYtarget*(A*((K+Tr-B)^(alpha))*(N^(1-alpha)));
    GeneralEqmEqns_debt.GovBudgetBalance = @(G,B,r,n,IncomeTaxRevenue,tau_c,C) G+(r-n)*B-(IncomeTaxRevenue+tau_c*C);
    GeneralEqmEqns_debt.AccBeqBalance = @(Tr_beq,Tr) Tr_beq-Tr;
    GeneralEqmEqns_debt.DebtTarget = @(B,K,Tr,N,BdivYtarget,A,alpha) B-BdivYtarget*(A*((K+Tr-B)^(alpha))*(N^(1-alpha)));
    GEPriceParamNames_debt=[GEPriceParamNames,{'B'}];
    heteroagentoptions_debt=heteroagentoptions;
    heteroagentoptions_debt.fminalgo9.howtoupdate=[heteroagentoptions.fminalgo9.howtoupdate; {'DebtTarget','B',0,0.3}]; % DebtTarget positive if B too big, so subtract
    % Reforms: G and B fixed at their debt-benchmark levels
    GeneralEqmEqns_debt_reform=rmfield(GeneralEqmEqns_debt,{'GovSizeTarget','DebtTarget'});

    GridWelfare_debt=nan(length(DebtGDP_vec),length(tau_kappa0_vec_debt),size(tau_k_vec_debt,2));
    GridGEcondns_debt=nan(length(DebtGDP_vec),length(tau_kappa0_vec_debt),size(tau_k_vec_debt,2));
    GridTimes_debt=nan(length(DebtGDP_vec),length(tau_kappa0_vec_debt),size(tau_k_vec_debt,2));
    GridPrices_debt=nan(length(DebtGDP_vec),length(tau_kappa0_vec_debt),size(tau_k_vec_debt,2),length(GEPriceParamNames_reform));
    BenchPrices_debt=nan(length(DebtGDP_vec),length(GEPriceParamNames_debt)); % debt-benchmark eqm prices, in the order of GEPriceParamNames_debt
    BenchWelfare_debt=nan(length(DebtGDP_vec),1);
    if exist('./SavedOutput/CKK2009_debt_progress.mat','file')
        temp=load('./SavedOutput/CKK2009_debt_progress.mat','GridWelfare_debt','GridGEcondns_debt','GridTimes_debt','GridPrices_debt','BenchPrices_debt','BenchWelfare_debt');
        nk_saved=size(temp.GridWelfare_debt,3); % the saved tau_k grid can be shorter (a grid that is extended by appending values keeps its done points)
        GridWelfare_debt(:,:,1:nk_saved)=temp.GridWelfare_debt; GridGEcondns_debt(:,:,1:nk_saved)=temp.GridGEcondns_debt; GridTimes_debt(:,:,1:nk_saved)=temp.GridTimes_debt; GridPrices_debt(:,:,1:nk_saved,:)=temp.GridPrices_debt;
        BenchPrices_debt=temp.BenchPrices_debt; BenchWelfare_debt=temp.BenchWelfare_debt;
        fprintf('doPart(11): resuming, %i of %i debt benchmarks and %i of %i grid points already done \n', sum(~isnan(BenchWelfare_debt)), numel(BenchWelfare_debt), sum(~isnan(GridWelfare_debt(:))), numel(GridWelfare_debt))
    end

    for dd=1:length(DebtGDP_vec)
        if doDebtLevels(dd)==0
            continue % this debt level is left for another run
        end
        % Benchmark (US tax system) general eqm with debt/GDP=DebtGDP_vec(dd)
        Params_debt=Params_0; % benchmark taxes, warm start from the zero-debt benchmark prices
        Params_debt.BdivYtarget=DebtGDP_vec(dd);
        Params_debt.B=DebtGDP_vec(dd)*Stats_0.Y;
        if isnan(BenchWelfare_debt(dd))
            fprintf('doPart(11): benchmark general eqm with debt/GDP=%5.2f \n', DebtGDP_vec(dd))
            tic;
            [p_eqm_debt0,GeneralEqmConditions_debt0]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, N_i, [], pi_z, d_grid, a_grid, z_grid,jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns_debt, Params_debt, DiscountFactorParamNames, AgeWeightsParamNames, PTypeDistParamNames, GEPriceParamNames_debt,heteroagentoptions_debt,simoptions,vfoptions);
            fprintf('   took %8.1f seconds \n', toc)
            disp(p_eqm_debt0)
            disp(GeneralEqmConditions_debt0)
            for pp=1:length(GEPriceParamNames_debt)
                BenchPrices_debt(dd,pp)=p_eqm_debt0.(GEPriceParamNames_debt{pp});
                Params_debt.(GEPriceParamNames_debt{pp})=p_eqm_debt0.(GEPriceParamNames_debt{pp});
            end
            [V, ~]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,N_i, d_grid, a_grid, z_grid, pi_z, ReturnFn, Params_debt, DiscountFactorParamNames,vfoptions);
            BenchWelfare_debt(dd)=sum(Params_debt.(PTypeDistParamNames{1}).*[V.ptype001(1,1+floor(n_z/2),1);V.ptype002(1,1+floor(n_z/2),1)]);
            save('./SavedOutput/CKK2009_debt_progress.mat','GridWelfare_debt','GridGEcondns_debt','GridTimes_debt','GridPrices_debt','BenchPrices_debt','BenchWelfare_debt','DebtGDP_vec','tau_kappa0_vec_debt','tau_k_vec_debt')
        end
        for pp=1:length(GEPriceParamNames_debt)
            Params_debt.(GEPriceParamNames_debt{pp})=BenchPrices_debt(dd,pp);
        end
        % Tax reforms: flat tau_k, flat tau_l above the deduction
        Params_debt.taxsystem=2;
        Params_debt.tau_kappa1=Inf;
        for ii1=1:length(tau_kappa0_vec_debt)
            Params_debt.tau_kappa0=tau_kappa0_vec_debt(ii1);
            for ii2=1:size(tau_k_vec_debt,2)
                if ~isnan(GridWelfare_debt(dd,ii1,ii2))
                    continue % already done (resumed run)
                end
                Params_debt.tau_k=tau_k_vec_debt(dd,ii2);
                if ii2>1 && GridGEcondns_debt(dd,ii1,ii2-1)<1e-3
                    warmstart=reshape(GridPrices_debt(dd,ii1,ii2-1,:),[],1);
                elseif ii1>1 && GridGEcondns_debt(dd,ii1-1,ii2)<1e-3
                    warmstart=reshape(GridPrices_debt(dd,ii1-1,ii2,:),[],1);
                else
                    warmstart=nan(length(GEPriceParamNames_reform),1);
                    for pp=1:length(GEPriceParamNames_reform)
                        warmstart(pp)=BenchPrices_debt(dd,strcmp(GEPriceParamNames_debt,GEPriceParamNames_reform{pp})); % debt-benchmark prices
                    end
                end
                for pp=1:length(GEPriceParamNames_reform)
                    Params_debt.(GEPriceParamNames_reform{pp})=warmstart(pp);
                end
                fprintf('doPart(11): debt/GDP=%5.2f, point [%i,%i], tau_l=%8.4f, tau_k=%8.4f \n', DebtGDP_vec(dd), ii1, ii2, Params_debt.tau_kappa0, Params_debt.tau_k)
                tic;
                [p_eqm,GeneralEqmConditions]=HeteroAgentStationaryEqm_Case1_FHorz_PType(n_d, n_a, n_z, N_j, N_i, [], pi_z, d_grid, a_grid, z_grid,jequaloneDist, ReturnFn, FnsToEvaluate, GeneralEqmEqns_debt_reform, Params_debt, DiscountFactorParamNames, AgeWeightsParamNames, PTypeDistParamNames, GEPriceParamNames_reform,heteroagentoptions_reform,simoptions,vfoptions);
                GridTimes_debt(dd,ii1,ii2)=toc;
                for pp=1:length(GEPriceParamNames_reform)
                    Params_debt.(GEPriceParamNames_reform{pp})=p_eqm.(GEPriceParamNames_reform{pp});
                    GridPrices_debt(dd,ii1,ii2,pp)=p_eqm.(GEPriceParamNames_reform{pp});
                end
                GEcondnsnames=fieldnames(GeneralEqmConditions);
                GridGEcondns_debt(dd,ii1,ii2)=0;
                for gg=1:length(GEcondnsnames)
                    GridGEcondns_debt(dd,ii1,ii2)=GridGEcondns_debt(dd,ii1,ii2)+abs(GeneralEqmConditions.(GEcondnsnames{gg}));
                end
                [V, ~]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,N_i, d_grid, a_grid, z_grid, pi_z, ReturnFn, Params_debt, DiscountFactorParamNames,vfoptions);
                GridWelfare_debt(dd,ii1,ii2)=sum(Params_debt.(PTypeDistParamNames{1}).*[V.ptype001(1,1+floor(n_z/2),1);V.ptype002(1,1+floor(n_z/2),1)]);
                fprintf('   welfare=%8.6f, CEV vs this debt benchmark=%8.4f percent, sum(abs(GE conditions))=%8.2e, GE solve took %8.1f seconds \n', GridWelfare_debt(dd,ii1,ii2), 100*((GridWelfare_debt(dd,ii1,ii2)/BenchWelfare_debt(dd))^(1/(Params.gamma_c*(1-Params.gamma)))-1), GridGEcondns_debt(dd,ii1,ii2), GridTimes_debt(dd,ii1,ii2))
                save('./SavedOutput/CKK2009_debt_progress.mat','GridWelfare_debt','GridGEcondns_debt','GridTimes_debt','GridPrices_debt','BenchPrices_debt','BenchWelfare_debt','DebtGDP_vec','tau_kappa0_vec_debt','tau_k_vec_debt')
            end
        end
    end

    % Optimum at each debt level whose grid is complete, and the Table 6 statistics there (prices from the grid search, so no re-solve)
    DebtLevelDone=~any(isnan(reshape(GridWelfare_debt,length(DebtGDP_vec),[])),2);
    fprintf('Debt levels with a complete grid: %s (of debt/GDP %s) \n', mat2str(DebtLevelDone'), mat2str(DebtGDP_vec))
    fprintf('%i of %i grid points done so far have no general eqm (sum(abs(GE conditions))>1e-3) \n', sum(GridGEcondns_debt(:)>=1e-3), sum(~isnan(GridGEcondns_debt(:))))
    Table6=nan(length(DebtGDP_vec),7); % columns: tau_k, tau_l, d_l (dollars), r, w, K, Hours (w, K, Hours not yet normalized)
    for dd=find(DebtLevelDone)'
        GridWelfare_eqm=shiftdim(GridWelfare_debt(dd,:,:),1);
        GridWelfare_eqm(shiftdim(GridGEcondns_debt(dd,:,:),1)>=1e-3)=-Inf; % only tax systems with a general eqm are candidates
        [~,optindex]=max(GridWelfare_eqm(:));
        [opt1,opt2]=ind2sub(size(GridWelfare_eqm),optindex);
        if opt1==1 || opt1==length(tau_kappa0_vec_debt) || opt2==1 || opt2==size(tau_k_vec_debt,2)
            fprintf('WARNING: debt/GDP=%5.2f, the grid optimum is on the edge of the grid; extend the grid \n', DebtGDP_vec(dd))
        end
        Params_debt=Params_0;
        Params_debt.BdivYtarget=DebtGDP_vec(dd);
        for pp=1:length(GEPriceParamNames_debt)
            Params_debt.(GEPriceParamNames_debt{pp})=BenchPrices_debt(dd,pp); % G and B from this debt level's benchmark
        end
        Params_debt.taxsystem=2;
        Params_debt.tau_kappa1=Inf;
        Params_debt.tau_kappa0=tau_kappa0_vec_debt(opt1);
        Params_debt.tau_k=tau_k_vec_debt(dd,opt2);
        for pp=1:length(GEPriceParamNames_reform)
            Params_debt.(GEPriceParamNames_reform{pp})=GridPrices_debt(dd,opt1,opt2,pp);
        end
        [V, Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_z,N_j,N_i, d_grid, a_grid, z_grid, pi_z, ReturnFn, Params_debt, DiscountFactorParamNames,vfoptions);
        StationaryDist=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,Policy,n_d,n_a,n_z,N_j,N_i,pi_z,Params_debt, simoptions);
        AggVars=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate, Params_debt, n_d, n_a, n_z,N_j,N_i, d_grid, a_grid, z_grid, simoptions);
        AggVarsExtra=EvalFnOnAgentDist_AggVars_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate_Extra, Params_debt, n_d, n_a, n_z,N_j,N_i, d_grid, a_grid, z_grid, simoptions);
        % d_l in dollars: model units converted with GDP per capita of the (zero-debt) benchmark = $42,000 (CKK2009 pg 35)
        Table6(dd,:)=[Params_debt.tau_k, Params_debt.tau_kappa0, Params_debt.taxdeduction*42000/Stats_0.Y, Params_debt.r, Params_debt.w, AggVars.K.Mean+AggVars.Tr.Mean-Params_debt.B, AggVarsExtra.HoursWorked.Mean/(1-AggVars.MassRetired.Mean)];
        fprintf('Debt/GDP=%5.2f: optimum tau_k=%5.2f, tau_l=%5.2f, CEV vs this debt benchmark %6.3f percent, sum(abs(GE conditions))=%8.2e \n', DebtGDP_vec(dd), Params_debt.tau_k, Params_debt.tau_kappa0, 100*((GridWelfare_debt(dd,opt1,opt2)/BenchWelfare_debt(dd))^(1/(Params.gamma_c*(1-Params.gamma)))-1), GridGEcondns_debt(dd,opt1,opt2))
    end
end
if doPart(11)==1 && all(DebtLevelDone) % Table 6 once all five debt levels are done
    % w, K and Hours normalized by their values in the zero-debt optimum (CKK2009 footnote 38)
    Table6(:,5:7)=Table6(:,5:7)./Table6(DebtGDP_vec==0,5:7);
    Table6_CKK2009=[24,20,13400,3.43,1.113,1.364,1.019; 39,20,10800,5.29,1.025,1.073,1.004; 43,20,10200,5.59,1.000,1.000,1.000; 43,20,9500,6.37,0.982,0.938,0.985; 55,21,4000,9.33,0.885,0.703,0.984];
    fprintf('Table 6: Government Debt and the Optimal Tax System (tau_k, tau_l, r in percent; w, K, Hours relative to the zero-debt optimum) \n')
    fprintf('%10s %8s %8s %10s %8s %8s %8s %8s \n','Debt/GDP','tau_k','tau_l','d_l','r','w','K','Hours')
    for dd=1:length(DebtGDP_vec)
        fprintf('%10.2f %8.0f %8.0f %10.0f %8.2f %8.3f %8.3f %8.3f   (replication)\n', DebtGDP_vec(dd), 100*Table6(dd,1), 100*Table6(dd,2), Table6(dd,3), 100*Table6(dd,4), Table6(dd,5:7))
        fprintf('%10s %8.0f %8.0f %10.0f %8.2f %8.3f %8.3f %8.3f   (CKK2009)\n', '', Table6_CKK2009(dd,:))
    end

    FID = fopen('./SavedOutput/LatexInputs/CKK2009_Table6.tex', 'w');
    fprintf(FID, 'Government Debt and the Optimal Tax System \\\\ \n');
    fprintf(FID, '\\begin{tabular*}{1.00\\textwidth}{@{\\extracolsep{\\fill}}lccccccc} \n \\hline \\hline \n');
    fprintf(FID, ' Debt/GDP ratio & $\\tau_k$ & $\\tau_l$ & $d_l$ & $r$ & $w$ & $K$ & Hours \\\\ \\hline \n');
    for dd=1:length(DebtGDP_vec)
        if DebtGDP_vec(dd)==0
            debtstr='0.00 (benchmark)';
        else
            debtstr=sprintf('%5.2f',DebtGDP_vec(dd));
        end
        fprintf(FID, ' %s & %3.0f & %3.0f & \\$%s & %4.2f & %5.3f & %5.3f & %5.3f \\\\ \n', debtstr, 100*Table6(dd,1), 100*Table6(dd,2), num2str(100*round(Table6(dd,3)/100),'%6.0f'), 100*Table6(dd,4), Table6(dd,5:7));
    end
    fprintf(FID, '\\hline \n \\end{tabular*} \n');
    fprintf(FID, '\\begin{minipage}[t]{1.00\\textwidth}{\\baselineskip=.5\\baselineskip \\vspace{.3cm} \\footnotesize{ \n');
    fprintf(FID, 'Note: $\\tau_k$, $\\tau_l$ and $r$ in percent; $w$, $K$ and Hours relative to the zero-debt optimum; $d_l$ converted to dollars with benchmark GDP per capita equal to \\$42,000. \n');
    fprintf(FID, '}} \\end{minipage}');
    fclose(FID);

    save('./SavedOutput/CKK2009_debt.mat','Table6','GridWelfare_debt','GridGEcondns_debt','GridTimes_debt','GridPrices_debt','BenchPrices_debt','BenchWelfare_debt','DebtGDP_vec','tau_kappa0_vec_debt','tau_k_vec_debt')
end


%% End of run
if Params.headlessFigures==1
    set(0,'DefaultFigureVisible','on'); % do not leave an interactive session silently offscreen
end
fprintf('ConesaKitaoKrueger2009: run finished (doPart=%s)\n',mat2str(doPart))
diary off
