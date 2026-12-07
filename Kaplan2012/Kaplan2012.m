% Kaplan (2012) - Inequality and the life-cycle

% Record the full run (incl. any error) to Kaplan2012_Diary.txt, fresh each
% run (diary otherwise appends; if a run errors mid-way the diary stays on
% and captures the error, and the next run's header cleans up and restarts)
diary off
if exist('./Kaplan2012_Diary.txt','file'), delete('./Kaplan2012_Diary.txt'); end
diary ./Kaplan2012_Diary.txt

% Subcodes (data builds, moment functions, model fns, figures, checks) live
% in ./Kaplan2012subcodes/; MATLAB does not search subfolders of the working
% directory, so put it on the path. Note this does NOT change cwd, so the
% './Data/...' and './SavedOutput/...' paths inside the subcodes still
% resolve to here.
addpath('./Kaplan2012subcodes');

% On the server a copy of the VFI Toolkit sits alongside this driver (same
% convention as CKK2009/DFJ2010); locally this folder does not exist and
% the toolkit is already on the path.
if exist('./VFIToolkit-matlab','dir'); addpath(genpath('./VFIToolkit-matlab/')); end

% Which parts to run. Parts 3-9 replicate all of Kaplan's estimations (Tables 1, 2, 5 and 6);
% parts 3-5 use the benchmark model (set usehbar=0 below), parts 6-9 the time-endowment-shock model
% (usehbar=1) -- each estimation part checks this and errors on a mismatch.
%   doPart(1): solve the model at the current Params (value fn, stationary
%              dist, life-cycle profiles, plots, AllStats)
%   doPart(2): data target moments (per the fulldataload/dobootstrap flags
%              below), estimation targets, the estimation setup check
%              (which also needs doPart(1)), and the replication figures
%   doPart(3): Kaplan Table 1 column 1 -- the benchmark model estimated on FIRST MOMENTS
%              (his gamma=1.60, sigma=2.00, CV[phi]=1.27, borrowing limit -0.30; p-value 0.45)
%   doPart(4): Table 1 column 2 -- first moments with the borrowing limit fixed at 0 (Kaplan's
%              falsification: gamma=1.86, sigma=2.48, CV=0.98, overid p=0.00 -- the fit should collapse)
%   doPart(5): Table 1 column 3 -- the benchmark model on SECOND MOMENTS (means + variances of log
%              consumption and log hours), with the measurement-error variances sig2c/sig2h estimated
%              (his gamma=1.65, sigma=1.94, CV=1.16, borrowing limit -0.27, sig2h=0.03, sig2c=0.05;
%              overid p=0.00 -- Kaplan himself rejects here)
%   doPart(6)-(9): Table 2 columns 1-4 -- the time-endowment-shock model (usehbar=1). The 2x2 design:
%              parts 6/8 estimate chi (no phi-hbar correlation), parts 7/9 are the lazy-types variant
%              (chi=0, correlation rho estimated); parts 6/7 target means+variances (his p=0.28/0.26,
%              SHOULD pass -- the paper's headline), parts 8/9 add the three covariances (p=0.00).
%              Parts 8/9 start from parts 6/7's saved estimates. Roughly 20-25 hours per column (n_s=33).
% Part 2 saves its estimation inputs to SavedOutput/Kaplan2012_EstimInputs.mat, so after it has run
% once the estimation parts can load them and run with doPart(2)=0 (rerun part 2 whenever the data
% moments, the estimation stage, or the target selection change -- it is cheap under fulldataload=0).
% doPart(1) is only needed for the baseline plots/AllStats and the estimation setup check (which
% auto-skips without it) -- turn it off for pure estimation runs, as here.
doPart=[0,0,0,0,0,0,0,0,0]; % nothing to run: every estimation of Tables 1, 2, 5 and 6 is done and saved.
% Job D (2026-11-29, doPart=[0,0,0,0,0,0,0,0,1], usehbar=1, cohorteffects=1): part 9 skipped its main estimation and
% ran only the rho>=0 version of Table 6 column 4 (Kaplan2012_Estimation_Table6col4_rhononneg.mat).
% Cohort-effects jobs (cohorteffects=1): job B2 (2026-11-28, doPart=[0,0,0,0,0,0,0,0,1], usehbar=1) did part 9 =
% Table 6 column 4 from the year-effects Table 2 column 4 estimates.
% Job B1 (rerun 2026-11-27, doPart=[0,0,0,0,0,0,0,1,0]) did part 8 = column 3 from the year-effects Table 2
% column 3 estimates (the 2026-11-26 B1 run from the column 1 point stalled at its start). Each column
% takes ~10-11 hours plus its confidence intervals, so one column per job keeps under the 24-hour limit.
% Job B (2026-11-13, doPart=[0,0,0,0,0,1,1,1,1]) did parts 6 and 7 (Table 6 columns 1-2, saved) and was
% cancelled at the 24-hour limit in part 8, after its lsqnonlin had stopped but before its save.
% Job C (2026-11-12, doPart=[0,0,1,0,0,0,0,0,0], usehbar=0) ran the Table 5 column 1 Kaplan-start probe.
% Job A (2026-11-11, doPart=[0,0,1,1,1,0,0,0,0]) ran parts 3-5 with cohort effects = Kaplan's Table 5.
% (Its first attempt, 2026-11-09, also ran part 2 for the Figure 14 CEX re-merge: the merge succeeded, then
% DataSensitivity stopped on the server's outdated PSID file, so Figure 14 was drawn locally on 2026-11-10.)
% All nine year-effects estimation parts, dofitoutputs and dofitoutputs_t2 are
% done, and the PSID was rebuilt from the raw extract J367082 (weeks unemployed added for Kaplan's Figure 8;
% server run 2026-11-07, bootstrap rerun locally 2026-11-08). A raw PSID rebuild (fulldataload(1)=2) needs
% lots of memory (ImportPSIDdata holds ~90 million text cells; 64-128GB) and network access for FRED.

% Year or cohort effects in the targeted moments (Kaplan's Appendix I). cohorteffects=0: the main text, the
% first stage has education x year dummies (Tables 1 and 2). cohorteffects=1: education x cohort dummies and
% cohorts weighted equally in the second moments; parts 3-5 then estimate his Table 5 and parts 6-9 his
% Table 6, from SavedOutput/Kaplan2012_TargetMoments_PSID_cohort.mat, _CEX_cohort.mat and
% Kaplan2012_BootstrapMoments_cohort.mat (built by Kaplan2012_CohortMoments, docohortmoments in part 2), and
% save to Kaplan2012_Estimation_Table5colX.mat / Table6colX.mat. The year-effects side checks (part 3's
% weight sensitivity, the Kaplan-start probes) do not run under cohort effects. Part 2 itself is unaffected.
cohorteffects=0; % 1 for the Table 5-6 jobs logged above (and job D)
cohortsuffix=''; tabT1='Table1'; tabT2='Table2';
if cohorteffects==1
    cohortsuffix='_cohort'; tabT1='Table5'; tabT2='Table6';
    fprintf('cohorteffects=1: estimation parts 3-5 give Kaplan Table 5 and parts 6-9 Table 6 (the "Kaplan comparison values" they print are his year-effects Tables 1-2) \n')
end

% Aims to match the joint distribution of hours worked, wages, and consumption
% To do so needs to add a form of 'involuntary unemployment', which is
% modeled as an exogenous shoch, hbar, that might be roughly understood as a reduced
% form version of search-labor market frictions.

n_h=21; % Number of grid points for endogenous labor supply (hours worked)
n_a=501; % Number of grid points for assets (odd, so that the cubic-spaced grid has a point exactly at zero)
% Note: Kaplan (2012) used EGM and 30 points on assets. Uses linear interpolation of policy fn

% Grid sizes for the labor productivity shocks
n_z=11; % AR(1) component (Kaplan (2012) uses 11 points for z)
n_epsilon=5; % iid component (Kaplan (2012) uses 5 points for epsilon)
% Grid sizes for the 'unemployment shock'
n_hbar=3; % Kaplan (2012) uses 3 points for hbar (in fact his codes appear to allow for 2 or 3; see discussion below where I create hbar)
usehbar=1; % job B (Table 6); jobs A and C (Table 5) used 0. 0 or 1, when this is set to zero it turns of hbar (makes it just one point equal to 1, which effectively disables it completely)
% usehbar=0 is Kaplan's BENCHMARK model (his Table 1: no time-endowment shocks, chi inert since hbar^chi=1):
% use it for the Table-1 estimation parts (doPart 3-5). usehbar=1 is the Table-2 model (unemployment shocks,
% chi active): use it for the Table-2 estimation parts (doPart 6-9). One run of this script = one model.

N_j=66; % Kaplan (2012): parameters.f90 reports that 36 years of working age and then 30 years retired

% Model has a permanent type of phi_i, and a permanent type on alpha_i
n_alpha=5; % Kaplan (2012) uses 5 points for alpha
n_phi=3; % Kaplan (2012) uses 3 points for phi
Names_i={'phi1alpha1','phi1alpha2','phi1alpha3','phi1alpha4','phi1alpha5','phi2alpha1','phi2alpha2','phi2alpha3','phi2alpha4','phi2alpha5','phi3alpha1','phi3alpha2','phi3alpha3','phi3alpha4','phi3alpha5'};

figure_c=0;

%% Difficulties with Replication

% Kaplan (2012) Table 3 in Appendix A reports the numbers of observations
% and unique households for the PSID data. He imposes a restriction that
% the household identifier ('Family Number' as PSID calls it) is less than
% or equal to 3000 ("I restrict attention to the corse Survey Research
% Center (SRC) subsample. This selection is imposed by retaining only those
% households with identifiers of 3000 or below", pg 501, and "(i) retain
% only SRC sample", also pg 501.) But despite this Table 3 reports that he
% has 16,920 unique households. How can restricting to 3000 households
% leave more than 3000 households? (Even his final sample, last line of
% Table 3, still reports containing 5469 'unique households'.)
% [My PSID downloaded sample originally has 14,818 households, but when I impose that the
% household identifier must be 3000 or less, I naturally end up with exactly
% 3000 households.]

% Question: Does Kaplan (2012) convert nominal to real income at some
% point? (Relatedly, when the restriction that income ,$1,000,000 is
% imposed on the sample, in which year-dollars is this measured?)


%% Parameters

% The parameters which will be estimated, and so just have initial guesses
% below, are:
% gamma, sigma, alowerbar, phi_i
% Kaplan (2012) actually does a nested calibration-SMM estimation
% The inner calibration step is determining beta and E[phi_i] (will also
% need to add two parameters related to the pensions; averageearnings and PensionScaleParam)
% Note Var(phi_i) is part of the SMM.

% Discount factor
Params.beta=0.99; % 0.98 is actual initial guess, line 47 of SetParameters.f90
    % Note that this is actually calibrated as the inner part of a nested optimization to targets the 75th-percentile of assets at age of retirement

% Preferences
Params.gamma=2.33; % CES utility (2.33 is actual initial value; line 14 SetParameters.f90)
Params.sigma=2.65; % curvature of labor utility (1/sigma equals the frisch elasticity) (2.65 is actual initial value; line 15 SetParameters.f90)

% Age
Params.J=N_j; % Kaplan (2012): parameters.f90 reports that 36 years of working age and then 30 years retired
Params.Jr=37;
Params.agej=1:1:Params.J;
% Initial age is age 29

% Minimum asset level: set BELOW (after the asset grid), as it is -0.15 average annualized wages and the
% wage-units conversion is only computed there. It will be estimated.

% (Gross) Asset returns
Params.R=1.03;

% Taxes
Params.tau_c=0.08; % consumption tax at 8%
Params.tau_a=0.4; % proportional tax on capital at 40% (person comment, seems ridiculously high)
Params.tau_l0=-0.00559;	% transfer at zero income
Params.tau_l1=0.63768;	% 1-marginal tax rate at earnings=1
Params.tau_l2=-0.13615;	% amount of progressivity

%% Preference heterogeneity: phi
% Note: Kaplan (2012) codes call this psi, but in paper it was called phi (or more specifically varphi in latex)
%
% Kaplan's paper spec is HourUtilPower (Parameters.f90: the only spec that
% "can handle hours constraints and progressive taxation"). Its branch of
% SetParameters.f90 (L21-33) parameterizes the heterogeneity via the
% "psipow" primitives and transforms to the phi that multiplies the
% hours-disutility term:
%   Ephipow  = 0.4   (initial guess; the inner calibration refines the
%                     location to hit aggregate hours = targethours)
%   CVphipow = 0.82  (initial guess; the CV is estimated in the SMM)
%   Vlogphipow = log(CVphipow^2+1)
%   Elogphipow = log(Ephipow) - Vlogphipow/2
%   Elogphi = (1-gamma)*Elogphipow - (gamma+sigma)*log(targethours)
%   Vlogphi = ((1-gamma)^2)*Vlogphipow
%   Ephi    = exp(Elogphi + Vlogphi/2)
% At the initial gamma=2.33, sigma=2.65 this gives Ephi ~ 448 and
% sigma_logphi ~ 0.95.
% NOTE: the transformation depends on the ESTIMATED gamma and sigma (and
% on targethours), so Elogphi/sigma_logphi/Ephi and the phi grid must be
% RE-DERIVED whenever gamma/sigma change during estimation (a
% ParametrizeParamsFn job when the estimation is wired up).
% [The previous initialization here (Elogphi=15, Vlogphi=0.036 -> Ephi ~
% 3.3e6) came from Kaplan's LeisUtilExpon/HourUtilExpon branch -- a
% different utility spec marked "these two have to be checked" / "cant
% handle estimation" in his own comments. It collapsed hours to ~0.02 and
% wealth to ~0, as the Aug-12 multicollinearity-check run revealed.]
Params.targethours=0.44; % Parameters.f90 L108 (was the aggregate-hours target of Kaplan's E[phi] inner calibration; enters the psipow transformation)
Params.Ephipow=0.4;
Params.CVphipow=0.82;
% The transformation, discretization (Tauchen with hyperparameter
% Tauchen_q=1, close to Tauchen-Hussey for so few points), and the
% per-type Params.phi assignments all live in Kaplan2012_PhiTransform,
% which is ALSO the estimation's ParametrizeParamsFn (the transformation
% depends on the estimated gamma, sigma, Ephipow, CVphipow, so it is
% re-derived at every estimation parameter guess). Here alpha_dist is not
% yet defined, so the statdist_phialpha step is skipped ([]); it is set
% further below via PTypeDist as before. Note that sigma_logphi is also
% needed for creating hbar because hbar can correlate with phi.
Tauchen_q=1;
[Params,phi_grid,phi_dist]=Kaplan2012_PhiTransform(Params,n_phi,n_alpha,[],n_hbar,usehbar,Tauchen_q);

%% Survival probabilities Params.sj(1)=1;
Params.sj=zeros(1,Params.J);
Params.sj(1:(Params.Jr-1))=1; % Sets survival probability to 1 for the pre-retirement periods
surprob=[0.977341, 0.977341, 0.977341, 0.977341, 0.977341, 0.968620727, 0.96566, 0.962699273, 0.959738545, 0.956777818, 0.950972, 0.946318091, 0.941664182, 0.937010273, 0.932356364, 0.920791364, 0.911035182, 0.901279, 0.891522818, 0.881766636, 0.872010455, 0.865099364, 0.858188273, 0.851277182, 0.844366091, 0.837455, 0.837455, 0.837455, 0.837455, 0]; % Contents of surprob.txt of Kaplan (2012)
Params.sj(Params.Jr:end)=surprob;

% Note that it is assumed there are perfect annuity markets to insure
% against survival risk (implemented by adjusting asset returns; coded inside return fn)
% To implement these I need the lag of sj
Params.sjlag=[1,Params.sj(2:end)];

%% Labor income is exogenous
% LoadDate.f90 points to files containing: kappa_j, sigma_alpha, sigma_eta, sigma_epsilon (vector), rho
% I have copy pasted from them in what follows.

% it consists of 
% i) a deterministic function of age, kappa
% ii) a permanent component, alpha_i
% iii) an AR(1) component, z
% iv) an iid component, epsilon (depends on age)

Params.tauchen_q=2; % Used for the iid labor productivity shock (epsilon) and for the AR(1) labor productivity shock (z)

% i) a deterministic function of age, kappa
Params.kappa_j=[2.576039, 2.620736, 2.663742, 2.705041, 2.744625, 2.782487, 2.818624, 2.853036, 2.885727, 2.916703, 2.945975, 2.973556, 2.999462, 3.023714, 3.046335, 3.067351, 3.086793, 3.104694, 3.12109, 3.136021, 3.149529, 3.161663, 3.172471, 3.182006, 3.190324, 3.197486, 3.203554, 3.208595, 3.212677, 3.215874, 3.218262, 3.219921, 3.220932, 3.221383, 3.221363, 3.220963]; % Contents of 'kappasmooth.txt' from Kaplan (2012) files
% Note, these values are just the working age ones (from Kaplan (2012)
% codes), need to fill in retirement as zeros
Params.kappa_j=[Params.kappa_j,zeros(1,Params.J-Params.Jr+1)];

% ii) a permanent component, alpha_i
Params.sigma_alpha=sqrt(0.05773452877297404); % ./WageData/varalpha.txt
[alpha_grid, pi_alpha]=discretizeAR1_FarmerToda(0,0,Params.sigma_alpha,n_alpha);
% Fill in the parameters from this
for ii=1:n_phi
    for aa=1:n_alpha
        Params.alpha.(['phi',num2str(ii),'alpha',num2str(aa)])=alpha_grid(aa);
    end
end
alpha_dist=pi_alpha(1,:)';

% As far as I can tell this essentially what Kaplan (2012) is doing in FnGridFixedEffect.f90; his codes 
% look like they should instead use InvNormPoints.f90, but since this is not included in his codes I assume
% it wasn't used (lines 58-78 of Grids.f90 have an if statement to chose between the two). He appears to 
% assume normal dist and definitely uses variance of alpha to set it up; actually it looks like he may be 
% effectively doing tauchen_q=lm, but I cannot find value of lm anywhere in his codes)

% iii) AR(1) labor productivity shock, epsilon
Params.sigma_eta=sqrt(0.01841961686991125); % ./WageDate/vareta.txt
% Note: Kaplan (2012) denotes by eta the innovation to the AR(1) process z.
Params.rho_z=0.948093766059053; %./WageDate/rho.txt
[z_grid, pi_z]=discretizeAR1_FarmerToda(0,Params.rho_z,Params.sigma_eta,n_z);
% Note:  This is a placeholder, the actual grid and transition matrix for z is created by ExogShockFn (have to do this as hbar depends on age)

% iv) iid labor productivity shock, epsilon
Params.sigma_epsilon=[sqrt([0.147279, 0.127092, 0.110595, 0.097373, 0.087037, 0.079216, 0.073564, 0.069755, 0.067486, 0.066478, 0.066470, 0.067227, 0.068534, 0.070199, 0.072051, 0.073942, 0.075747, 0.077361, 0.078702, 0.079711, 0.080350, 0.080604, 0.080479, 0.080004, 0.079229, 0.078228, 0.077096, 0.075950, 0.074929, 0.074194, 0.073930, 0.074341, 0.075654, 0.078121, 0.082013, 0.087623]),zeros(1,Params.J-Params.Jr+1)];
Params.rho_epsilon=0; % iid
[epsilon_grid, pi_epsilon]=discretizeAR1_FarmerToda(0,Params.rho_epsilon,Params.sigma_epsilon(1),n_epsilon); %[states, transmatrix], transmatix is (z,zprime)
% Note:  This is a placeholder, the actual grid and transition matrix for epsilon is created by EiidShockFn (have to do this as epsilon depends on age)
pi_epsilon=pi_epsilon(1,:)';

%% Unemployment shock

Params.chi=-0.59; % Determines impact of hbar shocks; will anyway be estimated
        % "<=1: 1 is standard case, 1/(1+sig) is linear, 0 is hpw only, <0 is strong aversion to unemployment"
        % -0.59 is actual initial value, line 16 SetParameters.f90

if usehbar==1
    % Use the age-conditional probability of unemployment (from unemppos.txt)
    Params.unemployprob=[[0.24540441, 0.23529412,0.22229508,0.19962917,0.18958687,0.1754386, 0.15982485, 0.14483907, 0.14086082, 0.13306682, 0.11352941, 0.12899408, 0.11347087, 0.10993789, 0.10291262, 0.11820013, 0.09589993, 0.08548851, 0.09455371, 0.1006865, 0.09695974, 0.09512195, 0.08455565, 0.09620477, 0.08231993, 0.07721281, 0.08835341, 0.09494324, 0.09041394, 0.08529742, 0.07710843, 0.0726817, 0.08552632, 0.08405797, 0.08753709, 0.08641975],zeros(1,Params.J-Params.Jr+1)];
    
    Params.corr_hbar_phi=1.2; % "correlation of pref het with hbar shocks" (line 19, SetParameters.f90)
    
    % Only n_hbar=2 and n_hbar=3 are permitted
    if n_hbar==2
        hbar_grid=[0.8;1];
                        
        % Due to correlation between hbar and phi the grid depends on phi
        hbar_dist=zeros(n_hbar,Params.J,n_phi); 
        for jj=1:Params.Jr-1 % count over age
            for phi_c=1:n_phi % count over phi
                currentphi=Params.phi.(['phi',num2str(phi_c),'alpha1']); % Note that the permanent type of alpha is irrelevant to the value of parameter phi
                hbar_dist(1,jj,phi_c)=(1+Params.corr_hbar_phi*currentphi/Params.Ephi)*Params.unemployprob(jj);
                hbar_dist(2,jj,phi_c)=1-hbar_dist(1,jj,phi_c);
            end
        end
        hbar_dist=min(max(hbar_dist,0),1); % Make sure values are from 0 to 1
        
        % pi_hbar is the relevant row of hbar_dist
        % pi_hbar= ones(n_hbar,1)*hbar_dist(:,jj,phi_c)';
        pi_hbar=ones(n_hbar,1)*hbar_dist(:,1,1)'; % Arbitrary one, is not used anyway
        
    elseif n_hbar==3
        hbar_grid=[0.8-0.17;0.8+0.17; 1];
        
        % Due to correlation between hbar and phi the grid depends on phi
        hbar_dist=zeros(n_hbar,Params.J,n_phi); 
        for jj=1:Params.Jr-1 % count over age
            for phi_c=1:n_phi % count over phi
                currentphi=Params.phi.(['phi',num2str(phi_c),'alpha1']); % Note that the permanent type of alpha is irrelevant to the value of parameter phi
                hbar_dist(1,jj,phi_c)=(1+Params.corr_hbar_phi*currentphi/Params.Ephi)*Params.unemployprob(jj)/2; % Now divided by 2
                hbar_dist(2,jj,phi_c)=hbar_dist(1,jj,phi_c);
                hbar_dist(3,jj,phi_c)=1-hbar_dist(1,jj,phi_c)-hbar_dist(2,jj,phi_c);
            end
        end
        hbar_dist=min(max(hbar_dist,0),1); % Make sure values are from 0 to 1
        
        % pi_hbar is the relevant row of hbar_dist
        % pi_hbar= ones(n_hbar,1)*hbar_dist(:,jj,phi_c)';
        pi_hbar=ones(n_hbar,1)*hbar_dist(:,1,1)'; % Arbitrary one, is not used anyway

%     % The following commented out section is based on FnGridHours.f90, but
%     % based on lines 166-195 of Grids.f90 it does not appear to have been used
%     hbar_grid=linspace(1/n_hbar,1,n_hbar)'; % hbar shock
%     % My understanding of FnGridHours.f90 is that hbar has the grid created
%     % by the line above, and probabilities are then done as iid normally
%     % distributed with varhbar as the variance.
%     Params.sigma_hbar=0.3;
%     
%     % Note that this is just the same way of assigning probabilities as
%     % Tauchen method would use, but with a predetermined grid
%     omega=1/n_hbar; %Note that all the points are equidistant by construction.
%     hbarj=ones(n_hbar,1)*hbar_grid';
%     P_part1=normcdf(hbarj+omega/2,0,Params.sigma_hbar); % This assumes a zero mean shock, best I can tell from FnGridHours.f90 this is what Kaplan (2012) uses
%     P_part2=normcdf(hbarj-omega/2,0,Params.sigma_hbar); % This assumes a zero mean shock
%     pi_hbar=P_part1-P_part2;
%     pi_hbar(:,1)=P_part1(:,1);
%     pi_hbar(:,n_hbar)=1-P_part2(:,n_hbar);
    
    elseif n_hbar==1
        n_hbar=1;
        hbar_grid=1; % when hbar=1, it effectively is non-existent
        pi_hbar=1;
    end
    
elseif usehbar==0
    n_hbar=1;
    hbar_grid=1; % when hbar=1, it effectively is non-existent
    pi_hbar=1;
end
% Note:  This is a placeholder, the actual grid and transition matrix for h is created by ExogShockFn (have to do this as epsilon depends on age)

%% Create exogenous shocks as a function of age (both the wage shocks, z and epsilon, and the unemployment shock h)
% Because epsilon depends on age, I need to set up the exogenous shocks as a function of age
if usehbar==1
    vfoptions.ExogShockFn=@(sigma_eta,rho_z,unemployprob,corr_hbar_phi,Ephi,phi, n_z, n_hbar) Kaplan2012_ExogShockFn(sigma_eta,rho_z,unemployprob,corr_hbar_phi,Ephi,phi, n_z, n_hbar);
else
    % With usehbar=0 the parameters unemployprob and corr_hbar_phi are never created (they live in the
    % usehbar==1 block above), so they must not be in the handle's signature: every shock rebuild otherwise
    % warns FAILED TO FIND PARAMETER for both, twice per age -- 843,480 warnings and a 1.4GB diary in the
    % 2026-10-14 estimation run. They are unused by the n_hbar==1 branch; 0,0 passed in their place.
    vfoptions.ExogShockFn=@(sigma_eta,rho_z,Ephi,phi, n_z, n_hbar) Kaplan2012_ExogShockFn(sigma_eta,rho_z,0,0,Ephi,phi, n_z, n_hbar);
end
simoptions.ExogShockFn=vfoptions.ExogShockFn;
% Because epsilon depends on age, I need to set up the iid shocks as a function of age
vfoptions.EiidShockFn=@(sigma_epsilon, n_epsilon) Kaplan2012_EiidShockFn(sigma_epsilon, n_epsilon);
simoptions.EiidShockFn=vfoptions.EiidShockFn;
% To do this I need all of these to be in Params, most are anyway but I need to add the following three
Params.n_z=n_z;
Params.n_epsilon=n_epsilon;
Params.n_hbar=n_hbar;

%% Distribution over permanent types (phi and alpha)
PTypeDist=kron(phi_dist,alpha_dist);


%% Population weights
% Kaplan (2012) uses population weights calculated from survival
% probabilities with implicit zero population growth
Params.n=0; % No population growth
Params.mewj=ones(1,Params.J);
for jj=2:length(Params.mewj)
    Params.mewj(jj)=Params.sj(jj-1)*Params.mewj(jj-1)/(1+Params.n);
end
Params.mewj=Params.mewj./sum(Params.mewj);
AgeWeightsParamNames={'mewj'};

%% Pensions
% "Pension benefits are calibrated to approximate the redistribution implicit in the U.S. Social Security 
% system. In the United States, Social Security benefits are a function of average qualifying earnings 
% over the highest 30 years. In the model, I approximate average earnings by using a function of the 
% fixed component of wages. [...] The approximation that I impose assumes that agents work average hours 
% in every year and earn average wages conditional on their fixed effect in every year.
% To match the progressivity of the U.S. Social Security system, I specify that benefits are equal to 90% 
% of approximated average earnings up to a given bend point, 32% from this first bend point to a second 
% bend point, and 15% beyond that. The two bend points are set at, respectively, 0.18 and 1.10 times 
% cross-sectional average gross earnings, based on U.S. legislation and individual earnings data for 1990. 
% Benefits are then scaled proportionately so that a worker earning average labor income each year is 
% entitled to a replacement rate of 34%. In October 2009, average Social Security benefits for those aged
% 65 years and older was $12,938, while average labor income was $41,335. This implies an
% average replacement rate of 34%."

% Need an initial guess for average earnings ( averageearnings=Mean of w*h*hbar over distribution of working age agents )
averageearnings=mean(exp(Params.kappa_j(1:Params.Jr-1))); % alpha, z and epsilon are all zero mean, so this will do

ScaleBendPoints=0; % My understanding of above paragraph from paper is that scale pension, not scale bend points
PensionScaleParam=0.34; % Used to target the 34% replacement rate
ssbend1=0.18*averageearnings;
ssbend2=1.1*averageearnings; % averageearnings=Mean of w*h*hbar over distribution of working age agents
if ScaleBendPoints==1
    ssbend1=ssbend1*PensionScaleParam;
    ssbend2=ssbend2*PensionScaleParam;
end

PensionShape=1; % 0: flat pension, 1: linear, 2: concave
if PensionShape==0
    relativepensionbenefits=1;
elseif PensionShape==1
    relativewagegrid=sum(PTypeDist.*repmat(sum(exp(Params.kappa_j(1:Params.Jr-1)+alpha_grid+z_grid(floor((n_z+1)/2))+epsilon_grid(floor((n_epsilon+1)/2))).*Params.mewj(1:Params.Jr-1),2),3,1),1); % this is the average wage
    relativepensionbenefits=relativewagegrid; % alpha-by-(Jr-1)
elseif PensionShape==2
    relativewagegrid=exp(Params.kappa_j(1:Params.Jr-1)+alpha_grid+z_grid(floor((n_z+1)/2))+epsilon_grid(floor((n_epsilon+1)/2)))./Params.mewj(1:Params.Jr-1);
    relativepensionbenefits=0.9*min(relativewagegrid,ssbend1)+0.32*min(max(relativewagegrid-ssbend1,0),ssbend2)+0.15*max(relativewagegrid-ssbend2,0);  % alpha-by-kappa
end
if ScaleBendPoints==0
    relativepensionbenefits=relativepensionbenefits*PensionScaleParam;
end
% relativepensionbenefits is of size  % alpha-by-(Jr-1)
relativepensionbenefits=mean(relativepensionbenefits,2); % Average of Jr-1 dimension
Params.pension=relativepensionbenefits;
% Pension depends on alpha, need to set it up for permanent-types which are based on phi and alpha
% Params.pension.phi1alpha1=relativepensionbenefits(1);
% Params.pension.phi1alpha2=relativepensionbenefits(2);
% Params.pension.phi1alpha3=relativepensionbenefits(3);
% Params.pension.phi1alpha4=relativepensionbenefits(4);
% Params.pension.phi1alpha5=relativepensionbenefits(5);
% Params.pension.phi2alpha1=relativepensionbenefits(1);
% Params.pension.phi2alpha2=relativepensionbenefits(2);
% Params.pension.phi2alpha3=relativepensionbenefits(3);
% Params.pension.phi2alpha4=relativepensionbenefits(4);
% Params.pension.phi2alpha5=relativepensionbenefits(5);
% Params.pension.phi3alpha1=relativepensionbenefits(1);
% Params.pension.phi3alpha2=relativepensionbenefits(2);
% Params.pension.phi3alpha3=relativepensionbenefits(3);
% Params.pension.phi3alpha4=relativepensionbenefits(4);
% Params.pension.phi3alpha5=relativepensionbenefits(5);



%% Grids
h_grid=linspace(0,1,n_h)';
% Wealth-units conversion, needed for the asset grid: wealth targets are in multiples of the average
% ANNUALIZED wage (hourly wage x 5200-hour endowment, Kaplan's Table-1 unit); the model counterpart is
% the average wage at full time endowment, mean(exp(kappa_j)) (alpha/z/epsilon are approx mean-zero).
% Deliberately a DIFFERENT object from averageearnings (mean of w*H, used for the pension bend points).
Params.avgannualizedwage=mean(exp(Params.kappa_j(1:Params.Jr-1)));
% Cubic-spaced asset grid covering -10 to +30 AVERAGE ANNUALIZED WAGES, in MODEL DOLLARS (signed cubic:
% dense near zero on BOTH sides, where the wealth mass and the estimated borrowing limit live; sparse at
% the top; n_a odd so a gridpoint sits EXACTLY at 0, where the initial wealth distribution has a point
% mass). THE x Params.avgannualizedwage SCALING IS ESSENTIAL: assets enter the budget constraint in model
% dollars (wages are exp(kappa)~13-25), while Kaplan's kmax=30 is in average-wage units because HIS code
% normalizes the average wage to 1 (his line 96) -- which this driver never does. Until 2026-10-16 the
% grid was [-10,30] MODEL DOLLARS = a ceiling of only ~1.46 average wages, so the p75-wealth target of
% 3.69 average wages was UNREACHABLE: estimation runs 3-4 "estimated" p75~1.37 (the grid ceiling) and
% runs 5-7 contorted into corners around a target the model could not represent.
a_grid=linspace(-1,1,n_a)';
a_grid=Params.avgannualizedwage*(30*(a_grid>=0)+10*(a_grid<0)).*(a_grid.^3);

% Minimum asset level (the borrowing limit), in MODEL DOLLARS like everything in the budget constraint:
% -0.15 average annualized wages is Kaplan's starting guess when the borrowing limit is estimated
% (SetParameters.f90 L53, EstimateBorrowLim==1; his point estimate is -0.30 wage units). Do NOT start it
% at 0: that is the upper bound of its constrainAtoB interval in the estimation, and a start ON the bound
% left the parameter stuck there (2026-10-12 run). (The initial-wealth distribution's negative branch
% truncates at alowerbar, so a negative value activates that branch.)
Params.alowerbar=-0.15*Params.avgannualizedwage;
                                      % Kaplan (2012) point estimate is just -0.3, but confidence interval
                                      % goes as low as -6.9, and I want plenty of space below this
% Kaplan (2012) codes show that uses a max for agrid of 30 (line 114 of parameters.f90)
% Note: The reason I don't use 40*linspace(0,1,n_a)^3-10 is that it would put heaps of points near -10, but then alowerbar means we won't use most of
% these points. For this reason I decided to use an evenly spaced grid which I normally would not do.

% Except that kappa_j with max alpha and max z, means wage is up to nearer 300!


%% Put in form for VFI Toolkit
n_s=[n_z, n_hbar];
s_grid=[z_grid; hbar_grid];
pi_s=kron(pi_hbar,pi_z); % Note, in reverse order
% Note:  This is a placeholder, the actual s_grid and pi_s created by ExogShockFn (have to do this as hbar depends on age)
vfoptions.n_e=n_epsilon;
vfoptions.e_grid=epsilon_grid;
vfoptions.pi_e=pi_epsilon;
% Note: This is a placeholder, the actual e_grid and pi_e are created by EiidShockFn (have to do this as epsilon depends on age)
n_d=n_h;
d_grid=h_grid;

N_j=Params.J;

%% Discount factor and return function
DiscountFactorParamNames={'beta'};

ReturnFn=@(h,aprime,a,z,hbar,epsilon,phi,alpha,gamma,chi,sigma,kappa_j,R,sjlag,tau_a,tau_c,tau_l0,tau_l1,tau_l2,alowerbar,pension,Jr,agej) Kaplan2012_ReturnFn(h,aprime,a,z,hbar,epsilon,phi,alpha,gamma,chi,sigma,kappa_j,R,sjlag,tau_a,tau_c,tau_l0,tau_l1,tau_l2,alowerbar,pension,Jr,agej);

%% Solve for the value function and policy fn
vfoptions.verbose=1;
% Grid interpolation layer: the policy (and hence the agent distribution and all moments) interpolates
% between asset gridpoints, so the moments vary SMOOTHLY with the parameters. Without it the p75-wealth
% target (a QuantileCutoffs moment, which returns a gridpoint value) is a stair function with the
% a_grid's 0.4-wide steps, and the derivative-based lsqnonlin cannot climb it: the 2026-10-13/14 runs
% fit every smooth moment and stalled on step tolerance with the (heavily weighted) p75 moment grossly
% missed. The estimation test banks run with this on for exactly this reason.
vfoptions.gridinterplayer=1;
vfoptions.ngridinterp=15;
simoptions.gridinterplayer=1;
simoptions.ngridinterp=15;
% Divide-and-conquer for the value function iteration (exploits monotonicity of the asset policy);
% used together with the grid interpolation layer for everything in Kaplan
vfoptions.divideandconquer=1;
if doPart(1)==1
    tic;
    [V, Policy]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_s, N_j,Names_i,d_grid, a_grid, s_grid, pi_s, ReturnFn, Params, DiscountFactorParamNames, vfoptions);
    timevf=toc
end

%% Initial distribution over (a,z,hbar,epsilon) at age j=1: jequaloneDist
% Kaplan's age-1 wealth endowment (SetParameters.f90 L56-65, Simulate.f90
% L30-60): conditional on alpha, a mixture of (i) a "zero or negative"
% branch with probability Pk0zero(alpha), wealth = -exp(lognormal),
% truncated below at the borrowing limit (collapses to a point mass at 0
% while alowerbar=0), and (ii) a positive lognormal branch; log|wealth|
% correlates with alpha within each branch. We use our own PSID refit of
% the 9 parameters (Kaplan2012_InitialWealthDist, Step 7 of the PSID
% moments script) rather than transplanting Kaplan's Fortran values
% (those were: Pk0zero=[0.32 0.28 0.25 0.15 0.16], Elogk0pos=-2.4,
% Vlogk0pos=2.4, CORR=0.10, Elogk0neg=-2.9, Vlogk0neg=2.1, CORR=0.17;
% the fit function prints a side-by-side comparison).
% Shocks at age 1: z_0=0 exactly (Kaplan footnote 12) so a point mass on
% the middle z gridpoint; epsilon from its age-1 iid distribution; hbar
% from its age-1 (phi-specific) distribution.
if ~exist('InitialWealthParams','var')
    try
        load('./SavedOutput/Kaplan2012_TargetMoments_PSID.mat','InitialWealthParams');
    catch
    end
end
if ~exist('InitialWealthParams','var')
    error('Kaplan2012: InitialWealthParams not found in SavedOutput/Kaplan2012_TargetMoments_PSID.mat (cache predates the initial-wealth fit). Set fulldataload(1)=1 in this driver (rebuilds the PSID moments from the cached restricted sample, minutes) or run Kaplan2012_EmpiricalMoments_PSID directly, then rerun.')
end
% jequaloneDist is set up AS A FUNCTION (toolkit convention: first four
% inputs are (a_grid,z_grid,n_a,n_z), remaining input names are looked up
% in Params). The toolkit re-evaluates it with the current Params every
% time the stationary distribution is computed — in particular at every
% parameter guess inside EstimateLifeCycleModel_PType_MethodOfMoments —
% so the initial distribution automatically tracks the ESTIMATED
% alowerbar (which truncates the negative branch) and the calibrated
% averageearnings (the wealth-units conversion). The actual construction
% lives in Kaplan2012_InitialDist.m.

% The 9 PSID-refitted initial wealth parameters into Params:
Params.Pk0zero      =InitialWealthParams.Pk0zero;
Params.Elogk0pos    =InitialWealthParams.Elogk0pos;
Params.Vlogk0pos    =InitialWealthParams.Vlogk0pos;
Params.CORRlogk0apos=InitialWealthParams.CORRlogk0apos;
Params.Elogk0neg    =InitialWealthParams.Elogk0neg;
Params.Vlogk0neg    =InitialWealthParams.Vlogk0neg;
Params.CORRlogk0aneg=InitialWealthParams.CORRlogk0aneg;
% Auxiliary objects the construction needs, also via Params:
% (Params.avgannualizedwage, the wealth-units conversion the initial-wealth fit uses, is set up in the
% Grids section above, where the asset grid needs it)
Params.initalphagrid=alpha_grid(:);     % alpha gridpoint values
Params.initepsdist=pi_epsilon(:);       % age-1 iid epsilon probabilities
if n_hbar==1
    Params.inithbardist=ones(1,n_phi);  % hbar disabled
else
    Params.inithbardist=reshape(hbar_dist(:,1,:),[n_hbar,n_phi]); % age-1 hbar dist by phi type
end
Params.n_phi=n_phi;
Params.n_alpha=n_alpha;

jequaloneDist=@(a_grid,z_grid,n_a,n_z,Pk0zero,Elogk0pos,Vlogk0pos,CORRlogk0apos,Elogk0neg,Vlogk0neg,CORRlogk0aneg,avgannualizedwage,sigma_alpha,alowerbar,initalphagrid,initepsdist,inithbardist,n_phi,n_alpha) ...
    Kaplan2012_InitialDist(a_grid,z_grid,n_a,n_z,Pk0zero,Elogk0pos,Vlogk0pos,CORRlogk0apos,Elogk0neg,Vlogk0neg,CORRlogk0aneg,avgannualizedwage,sigma_alpha,alowerbar,initalphagrid,initepsdist,inithbardist,n_phi,n_alpha);

% jequaloneDist-as-function requires the grids in simoptions:
simoptions.a_grid=a_grid;
simoptions.z_grid=s_grid;

Params.statdist_phialpha=PTypeDist;
PTypeDistParamNames={'statdist_phialpha'};

simoptions.n_e=vfoptions.n_e;
simoptions.e_grid=vfoptions.e_grid;
simoptions.pi_e=vfoptions.pi_e;

simoptions.parallel=5
simoptions.verbose=1
if doPart(1)==1
    tic;
    StationaryDist=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,Policy,n_d,n_a,n_s,N_j,Names_i,pi_s,Params,simoptions);
    timedist=toc
end

% Kaplan (2012) calculates average wage over stationary distribution, and
% for some reason on line 96 normalizes this to 1. But I am not sure where
% avwage is ever used again???

% Kaplan (2012) uses simpotions.nsim=50000, I instead use the stationary
% distribution to get the asymptotic moments directly


%% For computing aggregates and life cycle profiles
FnsToEvaluate.Assets = @(h,aprime,a,z,hbar,epsilon) a;
% Net worth in multiples of the average annualized wage: the units of
% Kaplan's wealth targets (targetP75K=3.52 is p75 of THIS at the last
% working age; our initial-wealth fit and the PSID Assets_p75ret moment
% use the same normalization)
FnsToEvaluate.AssetsNorm = @(h,aprime,a,z,hbar,epsilon,avgannualizedwage) a/avgannualizedwage;
FnsToEvaluate.wage = @(h,aprime,a,z,hbar,epsilon,kappa_j,alpha) exp(kappa_j+alpha+z+epsilon);
% log hourly wage (for the cov(log wage, log hours) estimation target;
% covariances are about within-age means, so the units constant in
% kappa_j is irrelevant there)
FnsToEvaluate.logwage = @(h,aprime,a,z,hbar,epsilon,kappa_j,alpha) kappa_j+alpha+z+epsilon;
FnsToEvaluate.pretaxearnings = @(h,aprime,a,z,hbar,epsilon,kappa_j,alpha) exp(kappa_j+alpha+z+epsilon)*h*hbar;
FnsToEvaluate.hoursworked = @(h,aprime,a,z,hbar,epsilon) h*hbar; % actual hours worked as a fraction of the time endowment (h is conditional on the hbar unemployment rescaling)
% log ANNUAL hours (5200-hour endowment, the units of the PSID log-hours
% moments). The +(h*hbar<=0) term makes nonwork points log(1)=0 instead
% of -Inf: those points are excluded by the hpos conditional restriction
% below, but a -Inf in the values matrix risks 0*(-Inf)=NaN inside
% weighted sums.
FnsToEvaluate.loghoursworked = @(h,aprime,a,z,hbar,epsilon) log(h*hbar*5200+(h*hbar<=0));
FnsToEvaluate.consumption = @(h,aprime,a,z,hbar,epsilon,alpha,kappa_j,R,sjlag,tau_a,tau_c,tau_l0,tau_l1,tau_l2,pension,Jr,agej) Kaplan2012_ConsumptionFn(h,aprime,a,z,hbar,epsilon,alpha,kappa_j,R,sjlag,tau_a,tau_c,tau_l0,tau_l1,tau_l2,pension,Jr,agej);
% log consumption: its mean enters the estimation as a SLOPE (differenced
% from the first age cell, so model units drop out) and its variance is
% scale-invariant. c>0 wherever any feasible choice exists (ReturnFn is
% -Inf at c<=0), but INFEASIBLE grid states (zero mass, never reached)
% can carry c<=0 at the stored policy, and gpuArray/arrayfun evaluates
% every grid point and errors on log of a negative real -- the max()
% floor keeps those dead states real-valued and harmless.
FnsToEvaluate.logcons = @(h,aprime,a,z,hbar,epsilon,alpha,kappa_j,R,sjlag,tau_a,tau_c,tau_l0,tau_l1,tau_l2,pension,Jr,agej) log(max(Kaplan2012_ConsumptionFn(h,aprime,a,z,hbar,epsilon,alpha,kappa_j,R,sjlag,tau_a,tau_c,tau_l0,tau_l1,tau_l2,pension,Jr,agej),1e-12));

% Conditional restriction: working (positive hours). Kaplan's hours and
% wage moments condition on working -- mean/variance of log hours and
% cov(log wage, log hours) are computed on this subpopulation.
simoptions.conditionalrestrictions.hpos = @(h,aprime,a,z,hbar,epsilon) (h*hbar>0);
simoptions.nquantiles=20; % p75 = QuantileCutoffs row 1+round(0.75*20)=16 (the wealth target)

%%
simoptions.whichstats=[1,1,1,0,0,0,0]; % Just mean, median, and std dev
if doPart(1)==1 % life-cycle profiles, plots, multicollinearity check, AllStats (closes after the AllStats call below)
tic;
LifeCycleProfiles=LifeCycleProfiles_FHorz_Case1_PType(StationaryDist, Policy, FnsToEvaluate, Params,n_d,n_a,n_s,N_j,Names_i,d_grid, a_grid, s_grid, simoptions);
timelcp=toc


% Plot life-cycle profile for mean of assets
figure_c=figure_c+1;
figure(figure_c)
plot(LifeCycleProfiles.Assets.Mean)

figure_c=figure_c+1;
figure(figure_c)
plot(cumsum(sum(sum(sum(sum(StationaryDist.phi1alpha1,5),4),3),2)))
hold on
plot(cumsum(sum(sum(sum(sum(StationaryDist.phi1alpha2,5),4),3),2)))
plot(cumsum(sum(sum(sum(sum(StationaryDist.phi1alpha3,5),4),3),2)))
hold off

figure_c=figure_c+1;
figure(figure_c)
plot(cumsum(sum(sum(sum(sum(StationaryDist.phi2alpha1,5),4),3),2)))
hold on
plot(cumsum(sum(sum(sum(sum(StationaryDist.phi2alpha2,5),4),3),2)))
plot(cumsum(sum(sum(sum(sum(StationaryDist.phi2alpha3,5),4),3),2)))
hold off

%%
fprintf('Run times are: vfi=%8.2f, statdist=%8.2f, lcp=%8.2f \n', timevf, timedist, timelcp)
fprintf('Giving a total run time of %8.2f \n', timevf+timedist+timelcp)

% Plot life-cycle profile for mean of assets for a few permanent types
figure_c=figure_c+1;
figure(figure_c)
plot(LifeCycleProfiles.Assets.phi1alpha1.Mean)
hold on
plot(LifeCycleProfiles.Assets.phi1alpha5.Mean)
plot(LifeCycleProfiles.Assets.phi3alpha1.Mean)
plot(LifeCycleProfiles.Assets.phi3alpha5.Mean)
hold off
legend('phi1 alpha1','phi1 alpha5','phi3 alpha1','phi3 alpha5')

%% Check the identification claim behind Kaplan's nested calibration
% Solves the model on small grids over beta and over an E[phi] scaling and
% reports (i) the correlation coefficient of the GMM-moment responses to the two
% parameters (near 1 = near-multicollinear = supports pinning them by
% calibration rather than estimation) and (ii) the elasticity matrix of
% the two calibration targets (p75 assets at Jr-1; aggregate hours) --
% expected to be strongly diagonal. Roughly 9 full model solves.
% (The toolkit's EstimateLifeCycleModel_MomentDerivatives would compute
% dm/dtheta directly, but it has no PType variant yet, and the grids also
% show monotonicity/curvature of the targets, which is what makes the
% nested secant root-finds trustworthy.)
docheckmulticollinearity=0; % already run and archived (appendix of LatexDoc + SavedOutput/Kaplan2012_CheckMulticollinearity.mat);
                            % set to 1 again for the re-check at the calibrated point once the estimation has run
if docheckmulticollinearity==1
    Kaplan2012_CheckMulticollinearityClaim;
end

%%

AllStats=EvalFnOnAgentDist_AllStats_FHorz_Case1_PType(StationaryDist,Policy, FnsToEvaluate,Params,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,simoptions);
end % doPart(1)


%% Measurement error
% Kaplan (2012), pg 478: I allow for the possibility that log hours, log
% earnings, and log consumption are contaminated with classical measurement
% error. Log wages hence contain measurement error from both hours and
% earnings. When estimating the model using first moments only, I use an
% external estimate of measurement error in wages. When estimating the
% model with data also on second moments, I estimate measurement error in
% earnings and hours directly, generating an implicit estimate for
% measurement error in wages.


% lines 77-81 of SetParameters.f90
% %MEASUREMENT ERROR
% err_cG = 0.05
% err_yG = 0.01
% err_hG = 0.01
% err_wG = err_hG + err_yG


%%
% Kaplan (2012), Appendix E:
% "For minimization of the simulated method of moments objective function, I use the
% derivative-free least squares algorithm of Zhang, Conn, and Scheinberg (2010). This is a
% trust region based approach that works by sequentially building up a series of smooth
% approximations to each of the moment conditions. It works well with nonsmooth ob-
% jective functions and requires far fewer function evaluations than other derivative-free
% algorithms, such as simplex methods or simulated annealing. However, the algorithm is
% only guaranteed to converge to a local minimum. Hence I conduct an extensive search
% of the parameter space using multiple restarts of the algorithm."


%% Before GMM we need to get the empirical moments
if doPart(2)==1 % data target moments, estimation targets, setup check, figures (closes after Kaplan2012_Figures below)

% Per-survey data workflow flag [PSID, CEX, CPS]:
%   2 = rebuild from RAW survey files (expensive: PSID imports the raw
%       extract, 64-128GB of memory; CEX re-imports missing per-year
%       intermediates + re-runs the slim merge; CPS pulls the IPUMS extract
%       via the API)
%   1 = rebuild panel/regressions/moments from the CACHED survey data
%       (PSID: re-applies the sample restrictions to
%       PSIDdata_unrestrictedsample.mat; CEX: CEXdata.mat; CPS:
%       CPSdata.mat, which is first rebuilt by re-parsing the saved
%       extract in Data/CPS/ if it was made by an older ImportCPSdata)
%       -- minutes; use after changing moments/panel code.
%       PSID and CEX modes 1-2 also save the Table 3 selection counts.
%       CPS modes 1-2 also save SavedOutput/Kaplan2012_CPSFigure3.mat.
%   0 = load the frozen SavedOutput/TargetMoments_*.mat (instant; needs
%       no Data/ folder; use when iterating on the model side)
fulldataload=[0,0,0]; % PSID, CEX, CPS, respectively. CEX re-merged with the Figure 14 categories on the server 2026-11-09. PSID rebuilt from raw J367082 on 2026-11-07 (weeks unemployed added). CPS outputs and Data/CPSdata.mat rebuilt 2026-12-07 with the fixed ImportCPSdata (doPart(2) with fulldataload=[0,0,1]).
% (modes 1/2 need the Data/ caches; CEX needs FRED and CPS mode 2 needs IPUMS network access, which
% the compute nodes may not have; CPS mode 1 needs no network)

% PSID head-income Pareto top-coding correction (used in
% Kaplan2012_EmpiricalMoments_PSID).
%   0 = leave censored observations at the survey cap (biases upper-tail
%       moments downward)
%   1 = Hill-MLE Pareto extrapolation per wave; replaces top-coded
%       observations with their conditional Pareto mean. See
%       paretoTopcodeCorrect.m for the procedure.
paretoTopcode=1;
% With fulldataload(1)==2, also save the raw PSID import to Data/PSIDrawdata.mat (1) or not (0). The file is
% ~32GB and nothing reads it back, so the default is not to write it.
savePSIDrawdata=0;

TargetMoments=struct();

% PSID is used for the model targets that depend on the FnsToEvaluate
% pretaxearnings, hoursworked, wage, and Assets, namely:
%   TargetMoments.AgeConditionalStats.pretaxearnings.Mean / .Variance
%   TargetMoments.AgeConditionalStats.hoursworked.Mean    / .Variance
%   TargetMoments.AgeConditionalStats.wage.Mean           / .Variance
%   TargetMoments.AgeConditionalStats.Assets.Mean         / .Variance
%   TargetMoments.AllStats.Assets.LorenzCurve / .Gini  (wealth distribution)
% Plus Kaplan's autocovariances of (residual) log earnings/hours/wages and
% the cross-covariances between wealth, wages and hours, which the toolkit
% does not produce as standard AgeConditionalStats; these are supplied via
%   TargetMoments.CustomModelStats.<name>
if fulldataload(1)>=1
    Kaplan2012_EmpiricalMoments_PSID;
    save ./SavedOutput/Kaplan2012_TargetMoments_PSID.mat TargetMoments_PSID InitialWealthParams
else
    load ./SavedOutput/Kaplan2012_TargetMoments_PSID.mat
    if ~exist('InitialWealthParams','var')
        % Cached Kaplan2012_TargetMoments_PSID.mat predates the initial-wealth fit
        % (Step 7 of the moments script). With fulldataload(1)==0 the
        % moments script loads the cached restricted sample, so this
        % self-healing re-run is minutes, not a full raw rebuild.
        Kaplan2012_EmpiricalMoments_PSID;
        save ./SavedOutput/Kaplan2012_TargetMoments_PSID.mat TargetMoments_PSID InitialWealthParams
    end
end
% Merge at the VARIABLE level (a top-level field copy would let the CEX
% AgeConditionalStats overwrite the PSID ones, etc.)
TargetMoments=Kaplan2012_MergeTargetMoments(TargetMoments,TargetMoments_PSID);

% CEX is used for the model targets that depend on a FnsToEvaluate
% returning nondurable consumption (not yet defined above; needs to be
% added as e.g. FnsToEvaluate.consumption alongside the existing four),
% namely:
%   TargetMoments.AgeConditionalStats.consumption.Mean / .Variance
% Plus Kaplan's autocovariances of (residual) log consumption and the
% cross-covariances of consumption with wages and hours, which are not
% standard AgeConditionalStats outputs; these are supplied via
%   TargetMoments.CustomModelStats.<name>
if fulldataload(2)>=1
    Kaplan2012_EmpiricalMoments_CEX;
    save ./SavedOutput/Kaplan2012_TargetMoments_CEX.mat TargetMoments_CEX
else
    load ./SavedOutput/Kaplan2012_TargetMoments_CEX.mat
end
TargetMoments=Kaplan2012_MergeTargetMoments(TargetMoments,TargetMoments_CEX);

% CPS is used for the Section-7 life-cycle moments of the cross-sectional
% distribution of hours (males only). These depend on the existing
% FnsToEvaluate.hoursworked, namely:
%   TargetMoments.AgeConditionalStats.hoursworked.QuantileCutoffs
%   TargetMoments.AgeConditionalStats.hoursworked.QuantileMeans
%   TargetMoments.AgeConditionalStats.hoursworked.LorenzCurve / .Gini
% i.e. the dispersion / quantile structure of hours by experience, as a
% complement to the PSID-sourced mean and variance of hours.
if fulldataload(3)>=1
    if fulldataload(3)==2
        % IPUMS API key used by Kaplan2012_EmpiricalMoments_CPS to pull the CPS
        % extract via getIPUMSdata (only needed for the raw re-pull, mode 2).
        % Get a (free) key at:
        %   https://account.ipums.org/api_keys
        ipums_api_key=''; % paste your own key here, e.g. ipums_api_key='abc123...'; (delete it again before sharing the code)
        if isempty(ipums_api_key)
            error('Kaplan2012: fulldataload(3)=2 re-pulls the CPS from IPUMS and needs an IPUMS API key. Get a (free) key at https://account.ipums.org/api_keys and put it in Kaplan2012.m on the line ipums_api_key=''''; just above this error (in the doPart(2) CPS block, under if fulldataload(3)==2). Delete it again before sharing the code. Or set fulldataload(3) to 0 or 1 to use the saved CPS data instead.')
        end
    end
    Kaplan2012_EmpiricalMoments_CPS;
    save ./SavedOutput/Kaplan2012_TargetMoments_CPS.mat TargetMoments_CPS
else
    load ./SavedOutput/Kaplan2012_TargetMoments_CPS.mat
end
TargetMoments=Kaplan2012_MergeTargetMoments(TargetMoments,TargetMoments_CPS);

%% Cohort-effects target moments and their bootstrap (Kaplan's Appendix I, Tables 5 and 6)
% docohortmoments = 1: Kaplan2012_CohortMoments rebuilds SavedOutput/Kaplan2012_TargetMoments_PSID_cohort.mat,
% _CEX_cohort.mat and Kaplan2012_BootstrapMoments_cohort.mat from the cached panels (CPU, ~30 min, needs
% FRED for the bootstrap's CPI). It runs before the year-effects bootstrap block below, which then reloads
% (or rebuilds) the year-effects covariance the rest of part 2 uses. Rerun it whenever the panels change.
docohortmoments=0; % last run locally 2026-11-08 (B=250, same seed as the year-effects bootstrap)
if docohortmoments==1
    Kaplan2012_CohortMoments
end

%% Bootstrap covariance matrix of the data moments
% Cluster bootstrap over the PSID (1968-lineage) and CEX (CU) samples;
% produces CoVarMatrixDataMoments for the estimation's standard errors,
% the figures' 95% CI bands, and CIs for the initial-wealth parameters.
%   dobootstrap = 1 : run Kaplan2012_BootstrapMoments (B=200, ~20-35 min;
%                     needs the cached panels, i.e. run the PSID/CEX
%                     moments at least once first)
%   dobootstrap = 0 : load the cached SavedOutput/Kaplan2012_BootstrapMoments.mat if
%                     present, else continue without (only needed for
%                     estimation std errors / CI bands)
dobootstrap=0; % bootstrap (incl. the estimation-layout covariance) last run locally 2026-11-08, B=250 (estimation-layout output unchanged up to rounding, ~1e-14); cached in SavedOutput/Kaplan2012_BootstrapMoments.mat

if dobootstrap==1
    Kaplan2012_BootstrapMoments; % leaves CoVarMatrixDataMoments etc. in the workspace and saves the mats
elseif exist('./SavedOutput/Kaplan2012_BootstrapMoments.mat','file')==2
    load ./SavedOutput/Kaplan2012_BootstrapMoments.mat CoVarMatrixDataMoments keptMask TargetMoments_boot_template ...
        CoVarMatrixDataMomentsEstim keptMaskEstim reliableMaskEstim estimmomentlabels LE1 LE2 LE3
    fprintf('Loaded bootstrap data-moment covariance from SavedOutput/Kaplan2012_BootstrapMoments.mat\n')
else
    fprintf('Note: no bootstrap covariance yet (set dobootstrap=1, or run Kaplan2012_BootstrapMoments; needed for estimation standard errors and the figures'' CI bands)\n')
end

%% Estimation target moments (merged Layer-2/3 GMM design)
% Select Kaplan's GMM targets out of the full data-moment structs, in the
% TargetMoments layout EstimateLifeCycleModel_PType_MethodOfMoments takes:
%   stage 1 (means-only, 72 cells): mean log hours | working (native
%     restricted AgeConditionalStats target), p75 net worth at the last
%     working age in avg-annualized-wage units (native QuantileCutoffs
%     target), mean-log-consumption SLOPE (CustomModelStats);
%   stage 2 (+72 cells): var log consumption, var log hours | working
%     (CustomModelStats because of the measurement-error mechanism);
%   stage 3 (+108 cells): cov(log wage, log hours) | working (PSID) and
%     cov(log cons, log wage), cov(log cons, log hours) (within-CEX).
% See Kaplan2012_SelectEstimTargets (data side) and
% Kaplan2012_EstimCustomStats (model side) for the full documentation.
estimstage=1; % 1 = means-only; 2 = adds the variance blocks; 3 = adds the covariance blocks
% (the estimation parts build their own stage's targets from the per-survey mats, so this
% stage-1 save only serves parts 3-4; parts 5+ load TargetMoments_PSID/_CEX directly)
TargetMomentsEstim=Kaplan2012_SelectEstimTargets(TargetMoments_PSID,TargetMoments_CEX,estimstage,N_j,simoptions.nquantiles,Params.Jr-1);

% Raw data profiles the model-side err mechanism needs (closured into the
% CustomModelStats hook; only read at stage 2)
estimdata.varlogc=TargetMoments_CEX.AgeConditionalStats.consumption.Variance(1:36);
estimdata.varlogh=TargetMoments_PSID.AgeConditionalStats.hoursworked.Variance(1:36);

% Save the estimation inputs so the estimation parts can run with doPart(2)=0 (they then load this
% plus the covariance pieces from Kaplan2012_BootstrapMoments.mat). Data only, no function handles (a saved
% anonymous handle binds the code as it was when saved -- the stale-handle trap); estimstage is baked
% in, so changing the stage means rerunning part 2.
save ./SavedOutput/Kaplan2012_EstimInputs.mat TargetMomentsEstim estimdata estimstage

% The estimation's CustomModelStats hook (toolkit signature, with the data
% profiles and stage closured in)
EstimCustomModelStats=@(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions) ...
    Kaplan2012_EstimCustomStats(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions,estimdata,estimstage,'residual');

% Check the whole estimation plumbing at the baseline solution BEFORE any
% estimation run: flatten the data targets with the toolkit's own
% vectorizer (errors on any naming/shape mistake), run the
% CustomModelStats hook once, compute the native targets' model values,
% and print the model-vs-data table. Costs one LifeCycleProfiles call on
% top of the solve chain already done above.
docheckestimsetup=1;
if docheckestimsetup==1 && doPart(1)==1 % needs the part-1 baseline solution
    [targetmomentvecEstim,~,~,~,~,~,~,~,acsmomentnamesEstim,acscummomentsizesEstim,~,~,cmsmomentnamesEstim,cmscummomentsizesEstim]=SetupTargetMoments_FHorz(TargetMomentsEstim,FnsToEvaluate,1,N_j,simoptions,Names_i);
    fprintf('Estim setup check: data target vector has %i elements, %i targeted (non-NaN) \n',length(targetmomentvecEstim),sum(~isnan(targetmomentvecEstim)))
    % Model-side native targets at the baseline
    simoptions_check=simoptions;
    simoptions_check.whichstats=[1,0,1,0,0,2,0]; % Mean, Variance, QuantileCutoffs (fast version)
    ACS_check=LifeCycleProfiles_FHorz_Case1_PType(StationaryDist,Policy,FnsToEvaluate,Params,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,simoptions_check);
    % Model-side CustomModelStats at the baseline
    CustomStats_check=EstimCustomModelStats(V,Policy,StationaryDist,Params,FnsToEvaluate,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,struct(),vfoptions,simoptions_check);
    % Field names and sizes must match the data side exactly (the
    % objectivefn extracts model CustomModelStats BY NAME)
    cmsfields=fieldnames(TargetMomentsEstim.CustomModelStats);
    for ff=1:length(cmsfields)
        if ~isfield(CustomStats_check,cmsfields{ff})
            error('Estim setup check: model CustomModelStats is missing the field %s',cmsfields{ff})
        elseif numel(CustomStats_check.(cmsfields{ff}))~=numel(TargetMomentsEstim.CustomModelStats.(cmsfields{ff}))
            error('Estim setup check: CustomModelStats.%s sizes differ, model %i vs data %i',cmsfields{ff},numel(CustomStats_check.(cmsfields{ff})),numel(TargetMomentsEstim.CustomModelStats.(cmsfields{ff})))
        end
    end
    % Model-vs-data at the baseline parameter values
    p75row=1+round(0.75*simoptions.nquantiles);
    fprintf('Estim setup check, baseline model vs data: \n')
    fprintf('  p75 net worth at j=%i (avg-annualized-wage units): model %8.3f, data %8.3f \n',Params.Jr-1,gather(ACS_check.AssetsNorm.QuantileCutoffs(p75row,Params.Jr-1)),TargetMomentsEstim.AgeConditionalStats.AssetsNorm.QuantileCutoffs(p75row,Params.Jr-1))
    meanloghrs_model=gather(ACS_check.hpos.loghoursworked.Mean(1:36));
    meanloghrs_data=TargetMomentsEstim.AgeConditionalStats.hpos.loghoursworked.Mean(1:36);
    fprintf('  mean log annual hours | working, avg over ages 1-36: model %8.3f, data %8.3f \n',mean(meanloghrs_model,'omitnan'),mean(meanloghrs_data,'omitnan'))
    fprintf('  consumption slope, age cell 35 minus cell 1 (i.e. last targeted cell): model %8.3f, data %8.3f \n',CustomStats_check.cons_slope(end),TargetMomentsEstim.CustomModelStats.cons_slope(end))
    if estimstage>=2
        fprintf('  var log consumption (incl err_c on model side), avg: model %8.4f, data %8.4f \n',mean(CustomStats_check.varlogc,'omitnan'),mean(TargetMomentsEstim.CustomModelStats.varlogc,'omitnan'))
        fprintf('  var log hours | working (incl err_h on model side), avg: model %8.4f, data %8.4f \n',mean(CustomStats_check.varlogh,'omitnan'),mean(TargetMomentsEstim.CustomModelStats.varlogh,'omitnan'))
    end
    if estimstage>=3
        fprintf('  cov(log wage, log hours) | working (model side less err_h), avg: model %8.4f, data %8.4f \n',mean(CustomStats_check.covwh,'omitnan'),mean(TargetMomentsEstim.CustomModelStats.covwh,'omitnan'))
        fprintf('  cov(log cons, log wage) | working, avg: model %8.4f, data %8.4f \n',mean(CustomStats_check.covcw,'omitnan'),mean(TargetMomentsEstim.CustomModelStats.covcw,'omitnan'))
        fprintf('  cov(log cons, log hours) | working, avg: model %8.4f, data %8.4f \n',mean(CustomStats_check.covch,'omitnan'),mean(TargetMomentsEstim.CustomModelStats.covch,'omitnan'))
    end
end

%% Replication figures from the data moments
% Data exhibits of Kaplan's appendices, rebuilt whenever the PSID or CEX data are: the profiles under his
% alternative empirical choices (Figures 11-13, 15; Appendix C) and the wage process (Table 4, Figure 16;
% Appendix E). Both read the cached panels in Data/ and save to SavedOutput/.
if fulldataload(1)>=1 || fulldataload(2)>=1
    Kaplan2012_DataSensitivity
end
if fulldataload(1)>=1
    Kaplan2012_WageProcess
end

% Kaplan (2012) data figures: Figures 1 and 2 (data lines + 95% bootstrap CI
% bands, model-fit lines at the Table 1 column 1 estimates), 3, 4, 10-13, 15
% and 16. Saves to SavedOutput/Graphs/.
Kaplan2012_Figures

end % doPart(2)

%% Part 3: GMM estimation of Kaplan Table 1 column 1 (benchmark model, first moments; the merged Layer-2/3 design)
% Kaplan's "Estimation with first moments" is the BENCHMARK model (usehbar=0, no time-endowment shocks,
% chi inert) estimated on the mean profiles: {gamma, sigma, CV[phi], borrowing limit}, with beta and
% E[phi] set by his nested calibrations. Our merged design (justified by the diagonality check, appendix
% of the LatexDoc: the old nested targets respond near-orthogonally to the two parameters) estimates beta
% and Ephipow jointly as well, against the same 72 first-moment targets (hours means, consumption slope,
% p75 wealth). estimstage=1 (set in part 2) builds exactly those targets. The initial guess is the
% current Params values. Runtime: every objective evaluation is a full solve chain (~2 min) plus the
% CustomModelStats calls; expect some hundreds of evaluations for lsqnonlin over 6 parameters.
% Parts 4-9 do Kaplan's remaining estimations, one column each.
if doPart(3)==1
    if doPart(2)==0 && cohorteffects==0
        % Part 2 saved everything the estimation needs (if these files are stale -- e.g. the targets or
        % stage changed -- rerun with doPart(2)=1, which rebuilds and resaves them)
        load ./SavedOutput/Kaplan2012_EstimInputs.mat TargetMomentsEstim estimdata estimstage
        load ./SavedOutput/Kaplan2012_BootstrapMoments.mat CoVarMatrixDataMomentsEstim keptMaskEstim reliableMaskEstim estimmomentlabels
        % The CustomModelStats hook is REBUILT here rather than loaded (a saved handle binds stale code)
        EstimCustomModelStats=@(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions) ...
            Kaplan2012_EstimCustomStats(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions,estimdata,estimstage,'residual');
    end
    if cohorteffects==1
        % Cohort-effects targets (Kaplan's Table 5): the stage-1 set built here from the cohort per-survey
        % moments, exactly as part 2 builds the year-effects one, with the cohort bootstrap covariance
        load(['./SavedOutput/Kaplan2012_TargetMoments_PSID',cohortsuffix,'.mat'],'TargetMoments_PSID')
        load(['./SavedOutput/Kaplan2012_TargetMoments_CEX',cohortsuffix,'.mat'],'TargetMoments_CEX')
        load(['./SavedOutput/Kaplan2012_BootstrapMoments',cohortsuffix,'.mat'],'CoVarMatrixDataMomentsEstim','keptMaskEstim','reliableMaskEstim','estimmomentlabels')
        estimstage=1;
        TargetMomentsEstim=Kaplan2012_SelectEstimTargets(TargetMoments_PSID,TargetMoments_CEX,estimstage,N_j,simoptions.nquantiles,Params.Jr-1);
        estimdata=struct();
        estimdata.varlogc=TargetMoments_CEX.AgeConditionalStats.consumption.Variance(1:36);
        estimdata.varlogh=TargetMoments_PSID.AgeConditionalStats.hoursworked.Variance(1:36);
        EstimCustomModelStats=@(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions) ...
            Kaplan2012_EstimCustomStats(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions,estimdata,estimstage,'residual');
    end
    if usehbar~=0 || estimstage~=1
        error('Kaplan2012: doPart(3) replicates Kaplan Table 1 column 1, which is the BENCHMARK model on FIRST moments: set usehbar=0 (and estimstage=1)')
    end

    % Quieten the per-evaluation toolkit prints (15 'Permanent type' lines per command per evaluation made
    % the 2026-10-13 diary 1.7GB); the parameter/objective traces from the commands' verbose=1 are kept
    vfoptions_estim=vfoptions; vfoptions_estim.verbose=0;
    simoptions_estim=simoptions; simoptions_estim.verbose=0;

    % ParametrizeParamsFn: re-derives everything phi-dependent from each guess of (gamma, sigma, CVphipow,
    % Ephipow) -- the psipow transform, the per-type Params.phi, the type masses statdist_phialpha, and the
    % age-1 hbar distribution. The objectivefn applies it BEFORE the type masses are read, so the type
    % distribution moves with the guess. (Needed by both the beta preamble and the estimation below.)
    ParametrizeParamsFn=@(P) Kaplan2012_PhiTransform(P,n_phi,n_alpha,alpha_dist,n_hbar,usehbar,Tauchen_q);

    %% beta preamble: Kaplan's nested beta-calibration ONCE, at the initial parameters -- OFF by default
    % History: built when runs 3-5 kept abandoning the wealth target, which looked like a sequential-basin
    % trap needing a wealth-consistent start (Kaplan's nested rtsecBetaKY logic). The real culprit turned
    % out to be the asset-grid units bug (target unreachable); with that fixed, run 8 (2026-10-16) escaped
    % a wealth-broken start on its own. At the CURRENT starting point the preamble cannot succeed anyway:
    % hours are tiny at the Ephipow=0.4 start, so there are no earnings for any beta to accumulate --
    % it burns ~30-60 min and returns beta~0.9997. Kept behind this flag because it IS useful for a start
    % where hours are roughly right (e.g. a multistart from Kaplan's published point): there it delivers
    % the wealth-consistent beta for that point, exactly as his nesting would.
    dobetapreamble=0;
    if dobetapreamble==1
    TargetMoments_beta=struct();
    TargetMoments_beta.AgeConditionalStats.AssetsNorm.QuantileCutoffs=TargetMomentsEstim.AgeConditionalStats.AssetsNorm.QuantileCutoffs; % just the p75-at-last-working-age cell (NaN everywhere else)
    caliboptions_beta=struct();
    caliboptions_beta.verbose=1;
    caliboptions_beta.constrain0to1={'beta'};
    % fminsearch, NOT the default lsqnonlin: the quantile-cutoff target is a stair function of beta (the
    % cutoff snaps to the asset grid), so lsqnonlin's finite differences see a zero gradient and it returns
    % the starting beta untouched (2026-10-15 run: two bit-identical evaluations, then "converged"). A
    % derivative-free search compares function VALUES across the simplex and converges to within about one
    % stair width (~0.09 asset-grid units at the target under the cubic n_a=501 grid), which is all a
    % starting point needs. (True shooting -- a root-find on the SIGNED residual, Kaplan's rtsecBetaKY --
    % is not available in the calibration command: its fminalgo=0 hands fzero the SQUARED objective.)
    caliboptions_beta.fminalgo=1;
    [CalibParams_beta,calibsummary_beta]=CalibrateLifeCycleModel_PType({'beta'},TargetMoments_beta,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,ParametrizeParamsFn,FnsToEvaluate,caliboptions_beta,vfoptions_estim,simoptions_estim);
    Params.beta=CalibParams_beta.beta;
    fprintf('beta preamble: beta=%.4f hits the p75-wealth target at the initial parameters (calibration objective %.3e) \n',Params.beta,calibsummary_beta.objvalue)
    end % dobetapreamble

    % Kaplan Table 1 column 1: the benchmark model (no time-endowment shocks) estimated on first moments.
    % Kaplan estimates {gamma, sigma, CV[phi], borrowing limit} with beta and E[phi] set by his nested
    % calibrations; our merged design (justified by the diagonality check, see the LatexDoc appendix)
    % estimates beta and Ephipow jointly instead, so six parameters. CVphipow IS estimated here, as Kaplan
    % does -- expect a wide CI (his: 1.27 with CI 0.65 to 14.2). His comparison values: gamma=1.60
    % (1.22,1.98), sigma=2.00 (1.31,3.13), borrowing limit -0.30 (-6.90,-0.10); overid p-value 0.45.
    % History: a 2026-10-12 run of a means-only HYBRID (usehbar=1 model, a combination Kaplan never ran)
    % wandered to degenerate corners twice (gamma=1 kills the phi heterogeneity through the (1-gamma)
    % factors; then gamma=5/sigma=44/Ephipow=41 with inelastic hours) -- hence the gamma box below and the
    % realignment of this part to Kaplan's actual exercise.
    EstimParamNames={'gamma','sigma','alowerbar','CVphipow','beta','Ephipow'};
    estimoptions.verbose=1;
    estimoptions.constrainpositive={'sigma','CVphipow','Ephipow'};
    estimoptions.constrain0to1={'beta'};
    estimoptions.constrainAtoB={'gamma','alowerbar'};
    estimoptions.constrainAtoBlimits.gamma=[1.05,5]; % NUMERICAL bound keeping gamma off the degenerate (1-gamma)=0
    % manifold (see the history note above); Kaplan's Table-1-col-1 estimate is 1.60, comfortably interior
    estimoptions.constrainAtoBlimits.alowerbar=[a_grid(1),0]; % borrowing limit: nonpositive, within the asset grid (start it strictly inside, see Params.alowerbar)

    % Model-side CustomModelStats hook (cons_slope + the err mechanism;
    % handle built in part 2, data profiles and estimstage closured in)
    estimoptions.CustomModelStats=EstimCustomModelStats;
    estimoptions.CustomModelStats_usergrids=1; % the hook receives s_grid exactly as the part-2 setup check called it

    % Weights: Kaplan's diagonal weighting, 1/bootstrap-variance of each
    % targeted moment (paper footnote 22; his diagweight(1)=0 on the
    % normalized consumption cell is moot here because cons_slope has the
    % reference cell differenced out). The bootstrap saved the covariance
    % over the stage-2 targeted cells in estimation order with the
    % stage-1 cells as the LEADING block, so the current stage's
    % covariance is the leading nTargeted-by-nTargeted block. The
    % NaN-pattern check errors if the frozen data moments have drifted
    % from the bootstrap layout (rerun Kaplan2012_BootstrapMoments then).
    targetvec_stage=SetupTargetMoments_FHorz(TargetMomentsEstim,FnsToEvaluate,1,N_j,simoptions,Names_i);
    nTargeted=sum(~isnan(targetvec_stage));
    if ~isequal(~isnan(targetvec_stage),keptMaskEstim(1:length(targetvec_stage)))
        error('Kaplan2012: the estimation targets'' NaN pattern differs from the bootstrap layout (Kaplan2012_BootstrapMoments.mat is stale -- rerun Kaplan2012_BootstrapMoments)')
    end
    CoVarDataMoments_stage=CoVarMatrixDataMomentsEstim(1:nTargeted,1:nTargeted);
    wdiag=1./diag(CoVarDataMoments_stage);
    wdiag(~reliableMaskEstim(1:nTargeted))=0; % never weight a fragile moment (all 180 reliable as of the 2026-10-08 bootstrap)
    % Kaplan's beta is a NESTED calibration to the p75-wealth target -- an EXACT constraint, not a weighted
    % moment. In the merged design that target is one moment among 72, and the 2026-10-13 run showed the
    % estimator simply sacrifices it (model 0.15 vs data 3.69, half the objective in that one cell) to buy
    % hours/consumption fit with a low beta. Upweighting it approximates the nested/exact treatment. (The
    % hours LEVEL, Kaplan's other nested target, needs no such help: the 36 hours-mean cells enforce it,
    % and that run matched it.) The standard errors still use the TRUE covariance (CoVarDataMoments_stage),
    % as GMM with a non-efficient W requires.
    p75weightfactor=100;
    labels_stage=estimmomentlabels(keptMaskEstim);
    p75idx=find(contains(labels_stage(1:nTargeted),'QuantileCutoffs'));
    wdiag_base=wdiag; % 1/bootstrap-variance, before the p75 factor (the weight-sensitivity block below reuses it)
    wdiag(p75idx)=p75weightfactor*wdiag_base(p75idx);
    WeightingMatrix=diag(wdiag);

    Params_startsnapshot=Params; % the initial point, kept clean for the second (multistart) estimation below

    % START AT THE BEST KNOWN POINT (run 8, 2026-10-16, objective 166): the objective is a minefield of
    % beta-local-minima (wealth is near-exponential in beta around beta*R=1), demonstrated the hard way on
    % 2026-10-17 when disabling the beta preamble changed the start from beta=0.9997 (the preamble's
    % output, which had accidentally placed run 8 in the good basin) to beta=0.99 and the SAME estimation
    % landed at objective 25,467. Starting at the recorded run-8 optimum reconverges quickly and
    % regenerates the saved results (which that run overwrote).
    % (Updated Oct 20: now the run-10 CHAMPION, found from the fair Kaplan-start probe -- objective 112.9
    % weighted / 68.9 with the p75 weight undone, which against chi2(66) is p=0.38, matching Kaplan's
    % p=0.45 fit quality under the same diagonal weighting convention. The run-8 basin reconverged to
    % 167.1 in the same run, so this is the better of the two known optima.)
    Params.gamma=1.1468;
    Params.sigma=3.0303;
    Params.alowerbar=-3.2072; % model dollars (-0.151 average annualized wages)
    Params.CVphipow=0.2251;
    Params.beta=0.9939;
    Params.Ephipow=4.5564;

    % domainestimation_t1c1=0 reuses the saved column-1 result (from this start) instead of re-running it, for a
    % run that only needs the Kaplan-start probe below. Set to 0 for the 2026-11-12 Table 5 probe job (the
    % cohort-effects column 1 from this start ran in job A, 2026-11-11).
    domainestimation_t1c1=0;
    if domainestimation_t1c1==0
        load(['./SavedOutput/Kaplan2012_Estimation_',tabT1,'col1.mat'],'EstimParams','EstimParamsConfInts','estsummary','timeestim','nTargeted')
        fprintf('Part 3: main estimation skipped, loaded the saved %s column 1 (objective %.2f) \n',tabT1,estsummary.objectivefnval)
    else
    estimtimer=tic;
    [EstimParams,EstimParamsConfInts,estsummary]=EstimateLifeCycleModel_PType_MethodOfMoments(EstimParamNames,TargetMomentsEstim,WeightingMatrix,CoVarDataMoments_stage,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,ParametrizeParamsFn,FnsToEvaluate,estimoptions,vfoptions_estim,simoptions_estim);
    timeestim=toc(estimtimer);

    fprintf('GMM estimation, Kaplan Table 1 column 1 (benchmark model, first moments, %i of them) done in %.1f hours \n',nTargeted,timeestim/3600)
    fprintf('  (Kaplan comparison values: gamma=1.60, sigma=2.00, CVphipow=1.27, alowerbar=-0.30; his beta and E[phi] were nested calibrations) \n')
    for pp=1:length(EstimParamNames)
        fprintf('  %-10s = %10.4f  (90%% CI: %10.4f to %10.4f) \n',EstimParamNames{pp},EstimParams.(EstimParamNames{pp}),EstimParamsConfInts.(EstimParamNames{pp})(1),EstimParamsConfInts.(EstimParamNames{pp})(2))
    end
    fprintf('  [alowerbar in average-annualized-wage units, Kaplan''s Table-1 unit: %8.4f (90%% CI: %8.4f to %8.4f)] \n',EstimParams.alowerbar/Params.avgannualizedwage,EstimParamsConfInts.alowerbar(1)/Params.avgannualizedwage,EstimParamsConfInts.alowerbar(2)/Params.avgannualizedwage)

    % One file per stage; no function handles in the save (stale-handle rule)
    save(['./SavedOutput/Kaplan2012_Estimation_',tabT1,'col1.mat'],'EstimParams','EstimParamsConfInts','estsummary','EstimParamNames','estimstage','timeestim','nTargeted')
    end % domainestimation_t1c1

    %% Second estimation: multistart probe from Kaplan's PUBLISHED Table-1-col-1 point
    % Tests whether Kaplan's basin beats the one found from our own start (run 8, 2026-10-16: objective
    % 166 at gamma=1.10, sigma=3.49, CV=0.37 -- far from his 1.60, 2.00, 1.27). If this start converges
    % to a LOWER objective near his values, the gap was a local-optimum story; if it converges back to
    % (or above) the first result, the gap is the merged-beta/Ephipow design (or data) and gets written
    % up as such. beta and E[phi] were nested in Kaplan, so no published values: beta starts at his 0.99
    % initial guess, Ephipow at run 8's hours-consistent 2.13 (his E[phi] was hours-clearing, so any
    % hours-sensible level serves as the analog; the Ephipow=0.4 start would give near-zero hours at
    % this gamma/sigma too). Roughly doubles the part-3 runtime.
    dosecondstart=0; % the multistart probe served its purpose on 2026-10-20 (found the current champion);
    % off by default so reruns are a single estimation -- re-enable for any future basin hunting
    if cohorteffects==1
        dosecondstart=1; % Table 5 column 1: Kaplan-start probe (2026-11-12) -- the start above (our Table 1
        % champion) gave J=268, p=0.00, where Kaplan passes at p=0.45
    end
    if dosecondstart==1
    Params_startKaplan=Params_startsnapshot;
    Params_startKaplan.gamma=1.60;
    Params_startKaplan.sigma=2.00;
    Params_startKaplan.CVphipow=1.27;
    Params_startKaplan.alowerbar=-0.30*Params_startKaplan.avgannualizedwage; % his point estimate, in model dollars
    Params_startKaplan.beta=0.9988; % wealth-consistent-ish: the 2026-10-17 probe used a raw beta=0.99 and got trapped
    % in a sigma->0 corner (objective 59,058) -- a handicapped test, since beta=0.99 starts wealth-broken (the
    % beta-local-minima problem above). 0.9988 is what that probe itself estimated for beta, i.e. the
    % wealth-delivering neighbourhood at Kaplan-like parameters.
    Params_startKaplan.Ephipow=2.13;
    if cohorteffects==1
        % His Table 5 column 1 point. His borrowing limit -10.0 is the end of the asset grid (a_grid(1) = -10
        % average annualized wages), and the constrainAtoB box needs a start strictly inside it, so -9.9.
        % beta and Ephipow as for the Table 1 probe (his E[phi] does not map into our transform; these are
        % the wealth- and hours-sensible values at Kaplan-like gamma and sigma).
        Params_startKaplan.gamma=2.01;
        Params_startKaplan.sigma=2.67;
        Params_startKaplan.CVphipow=1.56;
        Params_startKaplan.alowerbar=-9.9*Params_startKaplan.avgannualizedwage;
    end
    estimtimer=tic;
    [EstimParams_sK,EstimParamsConfInts_sK,estsummary_sK]=EstimateLifeCycleModel_PType_MethodOfMoments(EstimParamNames,TargetMomentsEstim,WeightingMatrix,CoVarDataMoments_stage,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,ReturnFn,Params_startKaplan,DiscountFactorParamNames,jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,ParametrizeParamsFn,FnsToEvaluate,estimoptions,vfoptions_estim,simoptions_estim);
    timeestim_sK=toc(estimtimer);
    fprintf('GMM estimation, Kaplan Table 1 column 1, SECOND START (from Kaplan''s published point) done in %.1f hours \n',timeestim_sK/3600)
    for pp=1:length(EstimParamNames)
        fprintf('  %-10s = %10.4f  (90%% CI: %10.4f to %10.4f) \n',EstimParamNames{pp},EstimParams_sK.(EstimParamNames{pp}),EstimParamsConfInts_sK.(EstimParamNames{pp})(1),EstimParamsConfInts_sK.(EstimParamNames{pp})(2))
    end
    fprintf('  [alowerbar in average-annualized-wage units, Kaplan''s Table-1 unit: %8.4f] \n',EstimParams_sK.alowerbar/Params.avgannualizedwage)
    fprintf('Multistart verdict: objective from our start %.2f vs from Kaplan''s start %.2f \n',estsummary.objectivefnval,estsummary_sK.objectivefnval)
    save(['./SavedOutput/Kaplan2012_Estimation_',tabT1,'col1_startKaplan.mat'],'EstimParams_sK','EstimParamsConfInts_sK','estsummary_sK','EstimParamNames','timeestim_sK')
    end % dosecondstart

    %% Weight-sensitivity check: the p75 factor at 1000 instead of 100, starting FROM the champion
    % The x100 on the p75-wealth moment stands in for Kaplan's nested (exact) beta-calibration; this checks
    % the estimates are not sensitive to that choice. Started at the factor-100 champion it reconverges
    % quickly; if the estimates barely move (and model p75 just grinds a little closer to 3.689), the
    % approximate-nesting choice is innocuous and goes in the write-up as a robustness line.
    doweightsensitivity=1;
    if doweightsensitivity==1 && cohorteffects==0 % year-effects robustness check only
        wdiag1000=wdiag_base;
        wdiag1000(p75idx)=1000*wdiag_base(p75idx);
        WeightingMatrix1000=diag(wdiag1000);
        estimtimer=tic;
        [EstimParams_w1000,EstimParamsConfInts_w1000,estsummary_w1000]=EstimateLifeCycleModel_PType_MethodOfMoments(EstimParamNames,TargetMomentsEstim,WeightingMatrix1000,CoVarDataMoments_stage,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,ParametrizeParamsFn,FnsToEvaluate,estimoptions,vfoptions_estim,simoptions_estim);
        timeestim_w1000=toc(estimtimer);
        fprintf('Weight-sensitivity (p75 factor 1000, started from the factor-100 champion) done in %.1f hours \n',timeestim_w1000/3600)
        for pp=1:length(EstimParamNames)
            fprintf('  %-10s = %10.4f  (factor-100 champion: %10.4f) \n',EstimParamNames{pp},EstimParams_w1000.(EstimParamNames{pp}),Params.(EstimParamNames{pp}))
        end
        save('./SavedOutput/Kaplan2012_Estimation_Table1col1_w1000.mat','EstimParams_w1000','EstimParamsConfInts_w1000','estsummary_w1000','EstimParamNames','timeestim_w1000')
    end

    % Put the better estimates into Params so anything added after this part (model-fit figures, Table-1
    % comparison, the multicollinearity re-check at the estimated point) works off them
    if dosecondstart==1 && estsummary_sK.objectivefnval<estsummary.objectivefnval
        fprintf('Multistart: the Kaplan-start estimates are the better ones, using those downstream \n')
        for pp=1:length(EstimParamNames)
            Params.(EstimParamNames{pp})=EstimParams_sK.(EstimParamNames{pp});
        end
    else
        for pp=1:length(EstimParamNames)
            Params.(EstimParamNames{pp})=EstimParams.(EstimParamNames{pp});
        end
    end
end % doPart(3)

%% Part 4: Kaplan Table 1 column 2 -- first moments with the borrowing limit FIXED AT ZERO
% Kaplan's falsification exercise: without borrowing the model cannot generate the upward-sloping hours
% profile and vastly overstates consumption growth (his col 2: gamma=1.86 (1.57,2.68), sigma=2.48
% (1.37,5.86), CV=0.98 (0.55,3.40); overid p-value 0.00 -- the POINT is that the fit collapses, showing
% borrowing is the key ingredient for the life-cycle means). alowerbar is NOT estimated: it is fixed at
% 0, and the initial wealth distribution's negative branch then collapses to a point mass at 0 (which is
% Kaplan's own treatment, his footnote 28). Self-contained (parts are independent): loads the estimation
% inputs itself when part 2 is off, starts from the part-3 champion values.
if doPart(4)==1
    if doPart(2)==0 && cohorteffects==0
        load ./SavedOutput/Kaplan2012_EstimInputs.mat TargetMomentsEstim estimdata estimstage
        load ./SavedOutput/Kaplan2012_BootstrapMoments.mat CoVarMatrixDataMomentsEstim keptMaskEstim reliableMaskEstim estimmomentlabels
        EstimCustomModelStats=@(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions) ...
            Kaplan2012_EstimCustomStats(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions,estimdata,estimstage,'residual');
    end
    if cohorteffects==1
        % Cohort-effects targets (Kaplan's Table 5): the stage-1 set built here from the cohort per-survey
        % moments, exactly as part 2 builds the year-effects one, with the cohort bootstrap covariance
        load(['./SavedOutput/Kaplan2012_TargetMoments_PSID',cohortsuffix,'.mat'],'TargetMoments_PSID')
        load(['./SavedOutput/Kaplan2012_TargetMoments_CEX',cohortsuffix,'.mat'],'TargetMoments_CEX')
        load(['./SavedOutput/Kaplan2012_BootstrapMoments',cohortsuffix,'.mat'],'CoVarMatrixDataMomentsEstim','keptMaskEstim','reliableMaskEstim','estimmomentlabels')
        estimstage=1;
        TargetMomentsEstim=Kaplan2012_SelectEstimTargets(TargetMoments_PSID,TargetMoments_CEX,estimstage,N_j,simoptions.nquantiles,Params.Jr-1);
        estimdata=struct();
        estimdata.varlogc=TargetMoments_CEX.AgeConditionalStats.consumption.Variance(1:36);
        estimdata.varlogh=TargetMoments_PSID.AgeConditionalStats.hoursworked.Variance(1:36);
        EstimCustomModelStats=@(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions) ...
            Kaplan2012_EstimCustomStats(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions,estimdata,estimstage,'residual');
    end
    if usehbar~=0 || estimstage~=1
        error('Kaplan2012: doPart(4) replicates Kaplan Table 1 column 2, which is the BENCHMARK model on FIRST moments: set usehbar=0 (and estimstage=1)')
    end

    vfoptions_estim=vfoptions; vfoptions_estim.verbose=0;
    simoptions_estim=simoptions; simoptions_estim.verbose=0;
    ParametrizeParamsFn=@(P) Kaplan2012_PhiTransform(P,n_phi,n_alpha,alpha_dist,n_hbar,usehbar,Tauchen_q);

    % Start from the part-3 champion (run 10), with the borrowing limit imposed
    Params_col2=Params;
    Params_col2.gamma=1.1468;
    Params_col2.sigma=3.0303;
    Params_col2.CVphipow=0.2251;
    Params_col2.beta=0.9939;
    Params_col2.Ephipow=4.5564;
    Params_col2.alowerbar=0; % FIXED, not estimated, in this column

    EstimParamNames_col2={'gamma','sigma','CVphipow','beta','Ephipow'};
    estimoptions_col2=struct();
    estimoptions_col2.verbose=1;
    estimoptions_col2.constrainpositive={'sigma','CVphipow','Ephipow'};
    estimoptions_col2.constrain0to1={'beta'};
    estimoptions_col2.constrainAtoB={'gamma'};
    estimoptions_col2.constrainAtoBlimits.gamma=[1.05,5]; % same numerical bound as part 3
    estimoptions_col2.CustomModelStats=EstimCustomModelStats;
    estimoptions_col2.CustomModelStats_usergrids=1;

    % Weights: identical construction to part 3 (diagonal 1/bootstrap-variance, p75 cell x100)
    targetvec_col2=SetupTargetMoments_FHorz(TargetMomentsEstim,FnsToEvaluate,1,N_j,simoptions,Names_i);
    nTargeted_col2=sum(~isnan(targetvec_col2));
    if ~isequal(~isnan(targetvec_col2),keptMaskEstim(1:length(targetvec_col2)))
        error('Kaplan2012: the estimation targets'' NaN pattern differs from the bootstrap layout (Kaplan2012_BootstrapMoments.mat is stale -- rerun Kaplan2012_BootstrapMoments)')
    end
    CoVar_col2=CoVarMatrixDataMomentsEstim(1:nTargeted_col2,1:nTargeted_col2);
    wdiag_col2=1./diag(CoVar_col2);
    wdiag_col2(~reliableMaskEstim(1:nTargeted_col2))=0;
    labels_col2=estimmomentlabels(keptMaskEstim);
    p75idx_col2=find(contains(labels_col2(1:nTargeted_col2),'QuantileCutoffs'));
    wdiag_col2(p75idx_col2)=100*wdiag_col2(p75idx_col2);
    WeightingMatrix_col2=diag(wdiag_col2);

    estimtimer=tic;
    [EstimParams_col2,EstimParamsConfInts_col2,estsummary_col2]=EstimateLifeCycleModel_PType_MethodOfMoments(EstimParamNames_col2,TargetMomentsEstim,WeightingMatrix_col2,CoVar_col2,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,ReturnFn,Params_col2,DiscountFactorParamNames,jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,ParametrizeParamsFn,FnsToEvaluate,estimoptions_col2,vfoptions_estim,simoptions_estim);
    timeestim_col2=toc(estimtimer);

    fprintf('GMM estimation, Kaplan Table 1 column 2 (benchmark model, first moments, borrowing limit FIXED at 0) done in %.1f hours \n',timeestim_col2/3600)
    fprintf('  (Kaplan comparison values: gamma=1.86, sigma=2.48, CVphipow=0.98; his overid p-value is 0.00 -- the fit is SUPPOSED to collapse without borrowing) \n')
    for pp=1:length(EstimParamNames_col2)
        fprintf('  %-10s = %10.4f  (90%% CI: %10.4f to %10.4f) \n',EstimParamNames_col2{pp},EstimParams_col2.(EstimParamNames_col2{pp}),EstimParamsConfInts_col2.(EstimParamNames_col2{pp})(1),EstimParamsConfInts_col2.(EstimParamNames_col2{pp})(2))
    end
    save(['./SavedOutput/Kaplan2012_Estimation_',tabT1,'col2.mat'],'EstimParams_col2','EstimParamsConfInts_col2','estsummary_col2','EstimParamNames_col2','timeestim_col2','nTargeted_col2')
end % doPart(4)

%% Part 5: Kaplan Table 1 column 3 -- SECOND MOMENTS (means + variances), measurement-error variances estimated
% Kaplan's "estimation with second moments" on the benchmark model: the column-1 target set (hours
% means, consumption slope, p75 wealth) PLUS the variance of log consumption and the variance of log
% hours | working (his MatchVarCon/MatchVarHour flags; the covariances only enter in Table 2 columns
% 3-4). The measurement-error variances sig2c and sig2h are ESTIMATED parameters (his
% EstimateErrC/EstimateErrH): the model side reports modelvar+sig2 against the RAW data variances,
% identical to his model-vs-(data-sig2) moment conditions. His sig2y row is NOT a parameter here: per
% his MomentConditions.f90 it touches no targeted moment (only the err_w=err_y+err_h bookkeeping),
% which is why his own estimate is 0.00 -- with it the Jacobian would have a zero column.
% Kaplan's comparison values: gamma=1.65 (1.49,1.82), sigma=1.94 (1.75,2.12), CVphipow=1.16,
% borrowing limit -0.27, sig2h=0.03, sig2c=0.05; overid p-value 0.00 (he REJECTS here himself: second
% moments are where the benchmark model starts failing, his motivation for the Table-2 model).
% Self-contained: builds the stage-2 targets from the frozen per-survey moments (the saved
% EstimInputs is the stage-1 set), starts from the part-3 champion.
if doPart(5)==1
    load(['./SavedOutput/Kaplan2012_TargetMoments_PSID',cohortsuffix,'.mat'],'TargetMoments_PSID')
    load(['./SavedOutput/Kaplan2012_TargetMoments_CEX',cohortsuffix,'.mat'],'TargetMoments_CEX')
    load(['./SavedOutput/Kaplan2012_BootstrapMoments',cohortsuffix,'.mat'],'CoVarMatrixDataMomentsEstim','keptMaskEstim','reliableMaskEstim','estimmomentlabels')
    if usehbar~=0
        error('Kaplan2012: doPart(5) replicates Kaplan Table 1 column 3, which is the BENCHMARK model on second moments: set usehbar=0')
    end

    estimstage_col3=2; % means + variances (the covariance blocks are stage 3, Table 2 columns 3-4)
    TargetMomentsEstim_col3=Kaplan2012_SelectEstimTargets(TargetMoments_PSID,TargetMoments_CEX,estimstage_col3,N_j,simoptions.nquantiles,Params.Jr-1);
    % Raw data variance profiles: only read by the hook's 'residual' fallback, closured for signature
    % completeness (this column uses MEmode='estimated', where sig2c/sig2h come from Parameters)
    estimdata_col3.varlogc=TargetMoments_CEX.AgeConditionalStats.consumption.Variance(1:36);
    estimdata_col3.varlogh=TargetMoments_PSID.AgeConditionalStats.hoursworked.Variance(1:36);
    EstimCustomModelStats_col3=@(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions) ...
        Kaplan2012_EstimCustomStats(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions,estimdata_col3,estimstage_col3,'estimated');

    vfoptions_estim=vfoptions; vfoptions_estim.verbose=0;
    simoptions_estim=simoptions; simoptions_estim.verbose=0;
    ParametrizeParamsFn=@(P) Kaplan2012_PhiTransform(P,n_phi,n_alpha,alpha_dist,n_hbar,usehbar,Tauchen_q);

    % Start from the part-3 champion; sig2c/sig2h start at Kaplan's column-3 estimates (any small
    % positive value serves -- they enter the moments additively, so their Jacobian column is exact)
    Params_col3=Params;
    Params_col3.gamma=1.1468;
    Params_col3.sigma=3.0303;
    Params_col3.alowerbar=-3.2072; % model dollars (-0.151 average annualized wages)
    Params_col3.CVphipow=0.2251;
    Params_col3.beta=0.9939;
    Params_col3.Ephipow=4.5564;
    Params_col3.sig2c=0.05;
    Params_col3.sig2h=0.03;

    EstimParamNames_col3={'gamma','sigma','alowerbar','CVphipow','beta','Ephipow','sig2c','sig2h'};
    estimoptions_col3=struct();
    estimoptions_col3.verbose=1;
    estimoptions_col3.constrainpositive={'sigma','CVphipow','Ephipow','sig2c','sig2h'}; % sig2s are nonnegative by construction (classical ME variances)
    estimoptions_col3.constrain0to1={'beta'};
    estimoptions_col3.constrainAtoB={'gamma','alowerbar'};
    estimoptions_col3.constrainAtoBlimits.gamma=[1.05,5]; % same numerical bound as part 3
    estimoptions_col3.constrainAtoBlimits.alowerbar=[a_grid(1),0];
    estimoptions_col3.CustomModelStats=EstimCustomModelStats_col3;
    estimoptions_col3.CustomModelStats_usergrids=1;

    % Weights: identical construction to part 3 (diagonal 1/bootstrap-variance, p75 cell x100). The
    % bootstrap stores the stage-3 estimation layout with each stage's cells as the leading block, so
    % the stage-2 covariance is the leading nTargeted_col3-by-nTargeted_col3 block.
    targetvec_col3=SetupTargetMoments_FHorz(TargetMomentsEstim_col3,FnsToEvaluate,1,N_j,simoptions,Names_i);
    nTargeted_col3=sum(~isnan(targetvec_col3));
    if ~isequal(~isnan(targetvec_col3),keptMaskEstim(1:length(targetvec_col3)))
        error('Kaplan2012: the estimation targets'' NaN pattern differs from the bootstrap layout (Kaplan2012_BootstrapMoments.mat is stale -- rerun Kaplan2012_BootstrapMoments)')
    end
    CoVar_col3=CoVarMatrixDataMomentsEstim(1:nTargeted_col3,1:nTargeted_col3);
    wdiag_col3=1./diag(CoVar_col3);
    wdiag_col3(~reliableMaskEstim(1:nTargeted_col3))=0;
    labels_col3=estimmomentlabels(keptMaskEstim);
    p75idx_col3=find(contains(labels_col3(1:nTargeted_col3),'QuantileCutoffs'));
    wdiag_col3(p75idx_col3)=100*wdiag_col3(p75idx_col3);
    WeightingMatrix_col3=diag(wdiag_col3);

    estimtimer=tic;
    [EstimParams_col3,EstimParamsConfInts_col3,estsummary_col3]=EstimateLifeCycleModel_PType_MethodOfMoments(EstimParamNames_col3,TargetMomentsEstim_col3,WeightingMatrix_col3,CoVar_col3,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,ReturnFn,Params_col3,DiscountFactorParamNames,jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,ParametrizeParamsFn,FnsToEvaluate,estimoptions_col3,vfoptions_estim,simoptions_estim);
    timeestim_col3=toc(estimtimer);

    fprintf('GMM estimation, Kaplan Table 1 column 3 (benchmark model, second moments, %i of them) done in %.1f hours \n',nTargeted_col3,timeestim_col3/3600)
    fprintf('  (Kaplan comparison values: gamma=1.65, sigma=1.94, CVphipow=1.16, alowerbar=-0.27, sig2h=0.03, sig2c=0.05; his overid p-value is 0.00 -- he rejects on second moments himself) \n')
    for pp=1:length(EstimParamNames_col3)
        fprintf('  %-10s = %10.4f  (90%% CI: %10.4f to %10.4f) \n',EstimParamNames_col3{pp},EstimParams_col3.(EstimParamNames_col3{pp}),EstimParamsConfInts_col3.(EstimParamNames_col3{pp})(1),EstimParamsConfInts_col3.(EstimParamNames_col3{pp})(2))
    end
    fprintf('  [alowerbar in average-annualized-wage units, Kaplan''s Table-1 unit: %8.4f (90%% CI: %8.4f to %8.4f)] \n',EstimParams_col3.alowerbar/Params.avgannualizedwage,EstimParamsConfInts_col3.alowerbar(1)/Params.avgannualizedwage,EstimParamsConfInts_col3.alowerbar(2)/Params.avgannualizedwage)

    % J-statistic under the diagonal weighting convention (Kaplan fn 22), with the x100 p75 factor
    % undone (same computation as the column-1 table in dofitoutputs); p-value via gammainc to avoid
    % a Statistics Toolbox dependency: 1-chi2cdf(J,k)=1-gammainc(J/2,k/2)
    mvec_col3=estsummary_col3.currentmomentvec(:); tvec_col3=estsummary_col3.targetmomentvec(:);
    Jdiag_col3=sum(((mvec_col3-tvec_col3)./sqrt(diag(CoVar_col3))).^2);
    Jdf_col3=nTargeted_col3-length(EstimParamNames_col3);
    Jpval_col3=1-gammainc(Jdiag_col3/2,Jdf_col3/2);
    fprintf('  J-statistic (diagonal weights, p75 factor undone): %.2f vs chi2(%i), p-value %.4f (Kaplan: p=0.00) \n',Jdiag_col3,Jdf_col3,Jpval_col3)
    % Where the (expected) rejection comes from: per-block contributions to J
    labelsT_col3=labels_col3(1:nTargeted_col3);
    Jblocks_col3={'loghoursworked','QuantileCutoffs','cons_slope','varlogc','varlogh'};
    for bb=1:length(Jblocks_col3)
        bbidx=contains(labelsT_col3,Jblocks_col3{bb});
        fprintf('    J contribution, %-15s (%2i cells): %8.2f (model avg %8.4f, data avg %8.4f) \n',Jblocks_col3{bb},nnz(bbidx),sum(((mvec_col3(bbidx)-tvec_col3(bbidx))./sqrt(diag(CoVar_col3(bbidx,bbidx)))).^2),mean(mvec_col3(bbidx)),mean(tvec_col3(bbidx)))
    end

    % One file per column; no function handles in the save (stale-handle rule). Params is NOT
    % overwritten: the column-1 champion stays the benchmark for the fit outputs below.
    save(['./SavedOutput/Kaplan2012_Estimation_',tabT1,'col3.mat'],'EstimParams_col3','EstimParamsConfInts_col3','estsummary_col3','EstimParamNames_col3','timeestim_col3','nTargeted_col3','Jdiag_col3','Jdf_col3','Jpval_col3')

end % doPart(5)

%% Parts 6-9: Kaplan Table 2 -- the time-endowment-shock model (usehbar=1), four columns
% The 2x2 design (pinned from the paper's Table 2, p.494, and the Figure 8/9 captions):
%   variant axis: columns 1/3 ESTIMATE chi (the extensive/intensive nonseparability in the disutility,
%     phi*((hbar^chi)*h)^(1+sigma); chi<0 = strong aversion to unemployment spells) with NO phi-hbar
%     correlation (corr_hbar_phi=0); columns 2/4 are the "lazy types" variant: chi=0 FIXED and the
%     correlation rho estimated (unemployment probability (1+rho*phi_i/E[phi])*pi_t loads onto the
%     high-disutility types). Constraint boxes from his Estimation.f90: chi in (-1.999,0.999), rho in (-1,2).
%   moment axis: columns 1/2 target means+variances (stage 2, 144 moments -- same set as Table 1 col 3);
%     columns 3/4 add cov(logwage,loghours) (PSID) and cov(logc,logwage), cov(logc,loghours) (within-CEX)
%     (stage 3, 252 moments).
% All columns estimate sig2c/sig2h; sig2y stays excluded (zero Jacobian column -- Kaplan estimates it and
% his CIs, e.g. (0.04, 62.32) in his column 3, show exactly the unidentified-parameter signature).
% Expected outcomes: columns 1-2 PASS the overid test (his p=0.28/0.26 -- the paper's headline: the hbar
% shocks fix the dispersion-profile shape that rejected Table 1 col 3); columns 3-4 are rejected (p=0.00)
% but with a much better covariance fit. His nested-calibrated betas: 0.989/0.989/0.989/0.987.
% Runtime: n_s=33 triples the solve cost over Table 1 (expect roughly 20-25 hours per column); parts 8/9
% start from parts 6/7's estimates (loading their mats when run in a separate job).

%% Part 6: Table 2 column 1 -- means+variances, chi estimated
if doPart(6)==1
    load(['./SavedOutput/Kaplan2012_TargetMoments_PSID',cohortsuffix,'.mat'],'TargetMoments_PSID')
    load(['./SavedOutput/Kaplan2012_TargetMoments_CEX',cohortsuffix,'.mat'],'TargetMoments_CEX')
    load(['./SavedOutput/Kaplan2012_BootstrapMoments',cohortsuffix,'.mat'],'CoVarMatrixDataMomentsEstim','keptMaskEstim','reliableMaskEstim','estimmomentlabels')
    if usehbar~=1
        error('Kaplan2012: doPart(6) replicates Kaplan Table 2 column 1, the TIME-ENDOWMENT-SHOCK model: set usehbar=1')
    end

    estimstage_t2c1=2; % means + variances
    TargetMomentsEstim_t2c1=Kaplan2012_SelectEstimTargets(TargetMoments_PSID,TargetMoments_CEX,estimstage_t2c1,N_j,simoptions.nquantiles,Params.Jr-1);
    estimdata_t2c1.varlogc=TargetMoments_CEX.AgeConditionalStats.consumption.Variance(1:36);
    estimdata_t2c1.varlogh=TargetMoments_PSID.AgeConditionalStats.hoursworked.Variance(1:36);
    EstimCustomModelStats_t2c1=@(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions) ...
        Kaplan2012_EstimCustomStats(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions,estimdata_t2c1,estimstage_t2c1,'estimated');

    vfoptions_estim=vfoptions; vfoptions_estim.verbose=0;
    simoptions_estim=simoptions; simoptions_estim.verbose=0;
    ParametrizeParamsFn=@(P) Kaplan2012_PhiTransform(P,n_phi,n_alpha,alpha_dist,n_hbar,usehbar,Tauchen_q);

    % START AT THE BEST KNOWN POINT (the 2026-10-30 run's optimum; that run started from the
    % Table-1-col-3 champion with chi=-0.36 and converged here in 10.3h -- J=201.07, p=0.0002,
    % chi~0, the usual gamma-low basin). Reconverges quickly and regenerates the saved results.
    % The dosecondstart probe below tests Kaplan's basin (his p=0.28 against our p=0.0002).
    % corr_hbar_phi=0 is the VARIANT DEFINITION (no phi-hbar correlation in the chi columns).
    Params_t2c1=Params;
    Params_t2c1.gamma=1.3139;
    Params_t2c1.sigma=2.5027;
    Params_t2c1.alowerbar=-3.3708; % model dollars (-0.159 average annualized wages)
    Params_t2c1.CVphipow=0.1761;
    Params_t2c1.beta=0.9952;
    Params_t2c1.Ephipow=11.0602;
    Params_t2c1.sig2c=0.0892;
    Params_t2c1.sig2h=0.0404;
    Params_t2c1.chi=-0.0464;
    Params_t2c1.corr_hbar_phi=0;

    EstimParamNames_t2c1={'gamma','sigma','alowerbar','CVphipow','beta','Ephipow','sig2c','sig2h','chi'};
    estimoptions_t2c1=struct();
    estimoptions_t2c1.verbose=1;
    estimoptions_t2c1.constrainpositive={'sigma','CVphipow','Ephipow','sig2c','sig2h'};
    estimoptions_t2c1.constrain0to1={'beta'};
    estimoptions_t2c1.constrainAtoB={'gamma','alowerbar','chi'};
    estimoptions_t2c1.constrainAtoBlimits.gamma=[1.05,5];
    estimoptions_t2c1.constrainAtoBlimits.alowerbar=[a_grid(1),0];
    estimoptions_t2c1.constrainAtoBlimits.chi=[-1.999,0.999]; % Kaplan's own box (Estimation.f90 L175-176)
    estimoptions_t2c1.CustomModelStats=EstimCustomModelStats_t2c1;
    estimoptions_t2c1.CustomModelStats_usergrids=1;

    targetvec_t2c1=SetupTargetMoments_FHorz(TargetMomentsEstim_t2c1,FnsToEvaluate,1,N_j,simoptions,Names_i);
    nTargeted_t2c1=sum(~isnan(targetvec_t2c1));
    if ~isequal(~isnan(targetvec_t2c1),keptMaskEstim(1:length(targetvec_t2c1)))
        error('Kaplan2012: the estimation targets'' NaN pattern differs from the bootstrap layout (Kaplan2012_BootstrapMoments.mat is stale -- rerun Kaplan2012_BootstrapMoments)')
    end
    CoVar_t2c1=CoVarMatrixDataMomentsEstim(1:nTargeted_t2c1,1:nTargeted_t2c1);
    wdiag_t2c1=1./diag(CoVar_t2c1);
    wdiag_t2c1(~reliableMaskEstim(1:nTargeted_t2c1))=0;
    labels_t2c1=estimmomentlabels(keptMaskEstim);
    p75idx_t2c1=find(contains(labels_t2c1(1:nTargeted_t2c1),'QuantileCutoffs'));
    wdiag_t2c1(p75idx_t2c1)=100*wdiag_t2c1(p75idx_t2c1);
    WeightingMatrix_t2c1=diag(wdiag_t2c1);

    % The column-1 point is CONFIRMED (Oct 30 + Oct 31 descents agree: J=196.79, p=0.0004) and its
    % outputs are saved, so the main estimation is OFF for the fair-probe run -- re-running the 9.5h
    % descent a third time buys nothing. Turn back on to regenerate the column-1 outputs from scratch.
    domainestimation_t2c1=0;
    if cohorteffects==1
        domainestimation_t2c1=1; % Table 6 column 1 has no saved point to reuse
    end
    if domainestimation_t2c1==0
        load ./SavedOutput/Kaplan2012_Estimation_Table2col1.mat EstimParams_t2c1 EstimParamsConfInts_t2c1 estsummary_t2c1 timeestim_t2c1 Jdiag_t2c1 Jdf_t2c1 Jpval_t2c1
        % the probe's prints below need these (the skipped main J-block would otherwise define them)
        tvec_t2c1=estsummary_t2c1.targetmomentvec(:);
        labelsT_t2c1=labels_t2c1(1:nTargeted_t2c1);
        Jblocks_t2c1={'loghoursworked','QuantileCutoffs','cons_slope','varlogc','varlogh'};
    else
    estimtimer=tic;
    [EstimParams_t2c1,EstimParamsConfInts_t2c1,estsummary_t2c1]=EstimateLifeCycleModel_PType_MethodOfMoments(EstimParamNames_t2c1,TargetMomentsEstim_t2c1,WeightingMatrix_t2c1,CoVar_t2c1,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,ReturnFn,Params_t2c1,DiscountFactorParamNames,jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,ParametrizeParamsFn,FnsToEvaluate,estimoptions_t2c1,vfoptions_estim,simoptions_estim);
    timeestim_t2c1=toc(estimtimer);

    fprintf('GMM estimation, Kaplan Table 2 column 1 (hbar model, means+variances, chi estimated, %i moments) done in %.1f hours \n',nTargeted_t2c1,timeestim_t2c1/3600)
    fprintf('  (Kaplan comparison values: gamma=2.33, sigma=2.10, CVphipow=0.21, alowerbar=-0.22, sig2h=0.02, sig2c=0.08, chi=-0.36; his overid p-value is 0.28 -- this column SHOULD pass) \n')
    for pp=1:length(EstimParamNames_t2c1)
        fprintf('  %-10s = %10.4f  (90%% CI: %10.4f to %10.4f) \n',EstimParamNames_t2c1{pp},EstimParams_t2c1.(EstimParamNames_t2c1{pp}),EstimParamsConfInts_t2c1.(EstimParamNames_t2c1{pp})(1),EstimParamsConfInts_t2c1.(EstimParamNames_t2c1{pp})(2))
    end
    fprintf('  [alowerbar in average-annualized-wage units, Kaplan''s Table-2 unit: %8.4f (90%% CI: %8.4f to %8.4f)] \n',EstimParams_t2c1.alowerbar/Params.avgannualizedwage,EstimParamsConfInts_t2c1.alowerbar(1)/Params.avgannualizedwage,EstimParamsConfInts_t2c1.alowerbar(2)/Params.avgannualizedwage)

    % J-statistic (diagonal weighting, p75 factor undone) and its per-block decomposition
    mvec_t2c1=estsummary_t2c1.currentmomentvec(:); tvec_t2c1=estsummary_t2c1.targetmomentvec(:);
    Jdiag_t2c1=sum(((mvec_t2c1-tvec_t2c1)./sqrt(diag(CoVar_t2c1))).^2);
    Jdf_t2c1=nTargeted_t2c1-length(EstimParamNames_t2c1);
    Jpval_t2c1=1-gammainc(Jdiag_t2c1/2,Jdf_t2c1/2);
    fprintf('  J-statistic (diagonal weights, p75 factor undone): %.2f vs chi2(%i), p-value %.4f (Kaplan: p=0.28) \n',Jdiag_t2c1,Jdf_t2c1,Jpval_t2c1)
    labelsT_t2c1=labels_t2c1(1:nTargeted_t2c1);
    Jblocks_t2c1={'loghoursworked','QuantileCutoffs','cons_slope','varlogc','varlogh'};
    for bb=1:length(Jblocks_t2c1)
        bbidx=contains(labelsT_t2c1,Jblocks_t2c1{bb});
        fprintf('    J contribution, %-15s (%2i cells): %8.2f (model avg %8.4f, data avg %8.4f) \n',Jblocks_t2c1{bb},nnz(bbidx),sum(((mvec_t2c1(bbidx)-tvec_t2c1(bbidx))./sqrt(diag(CoVar_t2c1(bbidx,bbidx)))).^2),mean(mvec_t2c1(bbidx)),mean(tvec_t2c1(bbidx)))
    end

    save(['./SavedOutput/Kaplan2012_Estimation_',tabT2,'col1.mat'],'EstimParams_t2c1','EstimParamsConfInts_t2c1','estsummary_t2c1','EstimParamNames_t2c1','timeestim_t2c1','nTargeted_t2c1','Jdiag_t2c1','Jdf_t2c1','Jpval_t2c1')

    end % domainestimation_t2c1

    %% Second estimation: FAIR multistart probe from Kaplan's PUBLISHED Table-2-column-1 point
    % The 2026-10-30 run landed in the gamma-low basin (gamma=1.31, chi~0) and REJECTS at p=0.0002
    % where Kaplan passes at p=0.28 -- too large a gap for pure design differences, so test his basin
    % directly. History: the 2026-10-31 probe started at his beta=0.989 and Ephipow=0.69 (inverted
    % from his E[phi]=66.4 through the SetParameters.f90 transform) and WRECKED (objective 86,023,
    % beta pinned at 1, hours level broken): his phi scale is hours-broken in OUR implementation (his
    % universal Ephipow=0.4 start gives near-zero hours here too, see the part-3 history), so that
    % test was handicapped exactly like the 2026-10-17 Table-1 probe at raw beta=0.99. The FAIR test
    % reproduces Kaplan's own nesting once: hold his structural point FIXED (gamma=2.33, sigma=2.10,
    % CV=0.21, alowerbar=-0.22 wages, chi=-0.36) and CALIBRATE (beta, Ephipow) to the p75-wealth
    % target and the mean-log-hours profile -- the two targets his nested root-finds hit -- then
    % estimate from that wealth-and-hours-consistent start. fminsearch (fminalgo=1), not the default
    % lsqnonlin: the grid-snapped p75 target has a zero finite-difference gradient (the dobetapreamble
    % lesson); a 2-D simplex handles both targets. Calibration ~4-8 hours, estimation ~10 hours.
    dosecondstart_t2c1=0; % SETTLED 2026-11-02: the fair probe's calibration found beta=1.0000 (bound)
    % with residual 0.61 left -- NO discount factor delivers his p75-wealth target at his structural
    % point in our implementation (his beta=0.989 does in his) -- and the estimation then walked BACK
    % toward our basin (gamma 2.33->1.49, chi -0.36->-0.22), ending at J=200.76 (statistically our
    % main 196.79) but weighted objective 591.49 vs our 222.29 (the gap = the sacrificed p75 cell).
    % Four descents agree: the gamma-low point is the optimum of OUR objective, and the p=0.0004-vs-
    % 0.28 gap is a design/implementation difference (write-up), not a missed basin.
    if dosecondstart_t2c1==1
    Params_t2c1_sK=Params;
    Params_t2c1_sK.gamma=2.33;
    Params_t2c1_sK.sigma=2.10;
    Params_t2c1_sK.CVphipow=0.21;
    Params_t2c1_sK.alowerbar=-0.22*Params.avgannualizedwage; % his point estimate, in model dollars
    Params_t2c1_sK.sig2c=0.08;  % the sig2s enter no calibration target and sit at his estimates for the estimation start
    Params_t2c1_sK.sig2h=0.02;
    Params_t2c1_sK.chi=-0.36;
    Params_t2c1_sK.corr_hbar_phi=0; % variant definition
    % Calibration starting values: beta at his published calibrated 0.989; Ephipow at the log-midpoint
    % of the bracket established by the 2026-10-31 wreck -- 0.69 (= his E[phi]=66.4 in our transform)
    % gives hours too LOW, while our-basin values ~11 give E[phi]~1.6, hours at the cap (the mapping
    % is monotone decreasing in Ephipow for gamma>1), so the hours-clearing value lies between.
    Params_t2c1_sK.beta=0.989;
    Params_t2c1_sK.Ephipow=2.8;

    TargetMoments_fair=struct();
    TargetMoments_fair.AgeConditionalStats.AssetsNorm.QuantileCutoffs=TargetMomentsEstim_t2c1.AgeConditionalStats.AssetsNorm.QuantileCutoffs; % just the p75 cell (NaN elsewhere)
    TargetMoments_fair.AgeConditionalStats.hpos.loghoursworked.Mean=TargetMomentsEstim_t2c1.AgeConditionalStats.hpos.loghoursworked.Mean;
    caliboptions_fair=struct();
    caliboptions_fair.verbose=1;
    caliboptions_fair.constrain0to1={'beta'};
    caliboptions_fair.constrainpositive={'Ephipow'};
    caliboptions_fair.fminalgo=1; % fminsearch (see header comment)
    calibtimer=tic;
    [CalibParams_fair,calibsummary_fair]=CalibrateLifeCycleModel_PType({'beta','Ephipow'},TargetMoments_fair,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,ReturnFn,Params_t2c1_sK,DiscountFactorParamNames,jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,ParametrizeParamsFn,FnsToEvaluate,caliboptions_fair,vfoptions_estim,simoptions_estim);
    Params_t2c1_sK.beta=CalibParams_fair.beta;
    Params_t2c1_sK.Ephipow=CalibParams_fair.Ephipow;
    fprintf('Fair probe, Table 2 column 1: nested calibration at Kaplan''s structural point done in %.1f hours (calibration objective %.3e) \n',toc(calibtimer)/3600,calibsummary_fair.objvalue)
    fprintf('  calibrated beta=%.4f, Ephipow=%.4f (wealth- and hours-consistent at gamma=2.33, sigma=2.10, CV=0.21, chi=-0.36) \n',Params_t2c1_sK.beta,Params_t2c1_sK.Ephipow)

    estimtimer=tic;
    [EstimParams_t2c1_sK,EstimParamsConfInts_t2c1_sK,estsummary_t2c1_sK]=EstimateLifeCycleModel_PType_MethodOfMoments(EstimParamNames_t2c1,TargetMomentsEstim_t2c1,WeightingMatrix_t2c1,CoVar_t2c1,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,ReturnFn,Params_t2c1_sK,DiscountFactorParamNames,jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,ParametrizeParamsFn,FnsToEvaluate,estimoptions_t2c1,vfoptions_estim,simoptions_estim);
    timeestim_t2c1_sK=toc(estimtimer);

    fprintf('GMM estimation, Kaplan Table 2 column 1, SECOND START (from Kaplan''s published point) done in %.1f hours \n',timeestim_t2c1_sK/3600)
    for pp=1:length(EstimParamNames_t2c1)
        fprintf('  %-10s = %10.4f  (90%% CI: %10.4f to %10.4f) \n',EstimParamNames_t2c1{pp},EstimParams_t2c1_sK.(EstimParamNames_t2c1{pp}),EstimParamsConfInts_t2c1_sK.(EstimParamNames_t2c1{pp})(1),EstimParamsConfInts_t2c1_sK.(EstimParamNames_t2c1{pp})(2))
    end
    fprintf('  [alowerbar in average-annualized-wage units: %8.4f] \n',EstimParams_t2c1_sK.alowerbar/Params.avgannualizedwage)
    mvec_t2c1_sK=estsummary_t2c1_sK.currentmomentvec(:);
    Jdiag_t2c1_sK=sum(((mvec_t2c1_sK-tvec_t2c1)./sqrt(diag(CoVar_t2c1))).^2);
    Jpval_t2c1_sK=1-gammainc(Jdiag_t2c1_sK/2,Jdf_t2c1/2);
    fprintf('  J-statistic (diagonal weights, p75 factor undone): %.2f vs chi2(%i), p-value %.4f (Kaplan: p=0.28) \n',Jdiag_t2c1_sK,Jdf_t2c1,Jpval_t2c1_sK)
    for bb=1:length(Jblocks_t2c1)
        bbidx=contains(labelsT_t2c1,Jblocks_t2c1{bb});
        fprintf('    J contribution, %-15s (%2i cells): %8.2f (model avg %8.4f, data avg %8.4f) \n',Jblocks_t2c1{bb},nnz(bbidx),sum(((mvec_t2c1_sK(bbidx)-tvec_t2c1(bbidx))./sqrt(diag(CoVar_t2c1(bbidx,bbidx)))).^2),mean(mvec_t2c1_sK(bbidx)),mean(tvec_t2c1(bbidx)))
    end
    fprintf('Multistart verdict, Table 2 column 1: objective from our start %.2f vs from Kaplan''s start %.2f \n',estsummary_t2c1.objectivefnval,estsummary_t2c1_sK.objectivefnval)
    calibobjective_fair=calibsummary_fair.objvalue; % scalars only in the save (stale-handle rule)
    save('./SavedOutput/Kaplan2012_Estimation_Table2col1_startKaplan.mat','EstimParams_t2c1_sK','EstimParamsConfInts_t2c1_sK','estsummary_t2c1_sK','EstimParamNames_t2c1','timeestim_t2c1_sK','Jdiag_t2c1_sK','Jpval_t2c1_sK','CalibParams_fair','calibobjective_fair')
    end % dosecondstart_t2c1
end % doPart(6)

%% Part 7: Table 2 column 2 -- means+variances, lazy types (chi=0, correlation estimated)
if doPart(7)==1
    load(['./SavedOutput/Kaplan2012_TargetMoments_PSID',cohortsuffix,'.mat'],'TargetMoments_PSID')
    load(['./SavedOutput/Kaplan2012_TargetMoments_CEX',cohortsuffix,'.mat'],'TargetMoments_CEX')
    load(['./SavedOutput/Kaplan2012_BootstrapMoments',cohortsuffix,'.mat'],'CoVarMatrixDataMomentsEstim','keptMaskEstim','reliableMaskEstim','estimmomentlabels')
    if usehbar~=1
        error('Kaplan2012: doPart(7) replicates Kaplan Table 2 column 2, the TIME-ENDOWMENT-SHOCK model: set usehbar=1')
    end

    estimstage_t2c2=2; % means + variances
    TargetMomentsEstim_t2c2=Kaplan2012_SelectEstimTargets(TargetMoments_PSID,TargetMoments_CEX,estimstage_t2c2,N_j,simoptions.nquantiles,Params.Jr-1);
    estimdata_t2c2.varlogc=TargetMoments_CEX.AgeConditionalStats.consumption.Variance(1:36);
    estimdata_t2c2.varlogh=TargetMoments_PSID.AgeConditionalStats.hoursworked.Variance(1:36);
    EstimCustomModelStats_t2c2=@(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions) ...
        Kaplan2012_EstimCustomStats(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions,estimdata_t2c2,estimstage_t2c2,'estimated');

    vfoptions_estim=vfoptions; vfoptions_estim.verbose=0;
    simoptions_estim=simoptions; simoptions_estim.verbose=0;
    ParametrizeParamsFn=@(P) Kaplan2012_PhiTransform(P,n_phi,n_alpha,alpha_dist,n_hbar,usehbar,Tauchen_q);

    % chi=0 is the VARIANT DEFINITION (lazy types: disutility of hours-per-week only); the correlation
    % rho=corr_hbar_phi is estimated, started at Kaplan's column-2 estimate. The shared parameters
    % start at the part-6 (hbar model, chi variant) estimates -- a closer model than the Table-1
    % champion the original (never-completed) 2026-10-30 part-7 job started from.
    Params_t2c2=Params;
    Params_t2c2.gamma=1.3062;
    Params_t2c2.sigma=2.5293;
    Params_t2c2.alowerbar=-3.3125; % model dollars (-0.156 average annualized wages)
    Params_t2c2.CVphipow=0.1589;
    Params_t2c2.beta=0.9950;
    Params_t2c2.Ephipow=11.2163;
    Params_t2c2.sig2c=0.0887;
    Params_t2c2.sig2h=0.0413;
    Params_t2c2.chi=0;
    Params_t2c2.corr_hbar_phi=0.74;

    EstimParamNames_t2c2={'gamma','sigma','alowerbar','CVphipow','beta','Ephipow','sig2c','sig2h','corr_hbar_phi'};
    estimoptions_t2c2=struct();
    estimoptions_t2c2.verbose=1;
    estimoptions_t2c2.constrainpositive={'sigma','CVphipow','Ephipow','sig2c','sig2h'};
    estimoptions_t2c2.constrain0to1={'beta'};
    estimoptions_t2c2.constrainAtoB={'gamma','alowerbar','corr_hbar_phi'};
    estimoptions_t2c2.constrainAtoBlimits.gamma=[1.05,5];
    estimoptions_t2c2.constrainAtoBlimits.alowerbar=[a_grid(1),0];
    estimoptions_t2c2.constrainAtoBlimits.corr_hbar_phi=[-1,2]; % Kaplan's own box (Estimation.f90 L143-144)
    estimoptions_t2c2.CustomModelStats=EstimCustomModelStats_t2c2;
    estimoptions_t2c2.CustomModelStats_usergrids=1;

    targetvec_t2c2=SetupTargetMoments_FHorz(TargetMomentsEstim_t2c2,FnsToEvaluate,1,N_j,simoptions,Names_i);
    nTargeted_t2c2=sum(~isnan(targetvec_t2c2));
    if ~isequal(~isnan(targetvec_t2c2),keptMaskEstim(1:length(targetvec_t2c2)))
        error('Kaplan2012: the estimation targets'' NaN pattern differs from the bootstrap layout (Kaplan2012_BootstrapMoments.mat is stale -- rerun Kaplan2012_BootstrapMoments)')
    end
    CoVar_t2c2=CoVarMatrixDataMomentsEstim(1:nTargeted_t2c2,1:nTargeted_t2c2);
    wdiag_t2c2=1./diag(CoVar_t2c2);
    wdiag_t2c2(~reliableMaskEstim(1:nTargeted_t2c2))=0;
    labels_t2c2=estimmomentlabels(keptMaskEstim);
    p75idx_t2c2=find(contains(labels_t2c2(1:nTargeted_t2c2),'QuantileCutoffs'));
    wdiag_t2c2(p75idx_t2c2)=100*wdiag_t2c2(p75idx_t2c2);
    WeightingMatrix_t2c2=diag(wdiag_t2c2);

    estimtimer=tic;
    [EstimParams_t2c2,EstimParamsConfInts_t2c2,estsummary_t2c2]=EstimateLifeCycleModel_PType_MethodOfMoments(EstimParamNames_t2c2,TargetMomentsEstim_t2c2,WeightingMatrix_t2c2,CoVar_t2c2,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,ReturnFn,Params_t2c2,DiscountFactorParamNames,jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,ParametrizeParamsFn,FnsToEvaluate,estimoptions_t2c2,vfoptions_estim,simoptions_estim);
    timeestim_t2c2=toc(estimtimer);

    fprintf('GMM estimation, Kaplan Table 2 column 2 (hbar model, means+variances, lazy types, %i moments) done in %.1f hours \n',nTargeted_t2c2,timeestim_t2c2/3600)
    fprintf('  (Kaplan comparison values: gamma=2.47, sigma=2.26, CVphipow=0.23, alowerbar=-0.22, sig2h=0.02, sig2c=0.08, rho=0.74; his overid p-value is 0.26 -- this column SHOULD pass) \n')
    for pp=1:length(EstimParamNames_t2c2)
        fprintf('  %-14s = %10.4f  (90%% CI: %10.4f to %10.4f) \n',EstimParamNames_t2c2{pp},EstimParams_t2c2.(EstimParamNames_t2c2{pp}),EstimParamsConfInts_t2c2.(EstimParamNames_t2c2{pp})(1),EstimParamsConfInts_t2c2.(EstimParamNames_t2c2{pp})(2))
    end
    fprintf('  [alowerbar in average-annualized-wage units, Kaplan''s Table-2 unit: %8.4f (90%% CI: %8.4f to %8.4f)] \n',EstimParams_t2c2.alowerbar/Params.avgannualizedwage,EstimParamsConfInts_t2c2.alowerbar(1)/Params.avgannualizedwage,EstimParamsConfInts_t2c2.alowerbar(2)/Params.avgannualizedwage)

    mvec_t2c2=estsummary_t2c2.currentmomentvec(:); tvec_t2c2=estsummary_t2c2.targetmomentvec(:);
    Jdiag_t2c2=sum(((mvec_t2c2-tvec_t2c2)./sqrt(diag(CoVar_t2c2))).^2);
    Jdf_t2c2=nTargeted_t2c2-length(EstimParamNames_t2c2);
    Jpval_t2c2=1-gammainc(Jdiag_t2c2/2,Jdf_t2c2/2);
    fprintf('  J-statistic (diagonal weights, p75 factor undone): %.2f vs chi2(%i), p-value %.4f (Kaplan: p=0.26) \n',Jdiag_t2c2,Jdf_t2c2,Jpval_t2c2)
    labelsT_t2c2=labels_t2c2(1:nTargeted_t2c2);
    Jblocks_t2c2={'loghoursworked','QuantileCutoffs','cons_slope','varlogc','varlogh'};
    for bb=1:length(Jblocks_t2c2)
        bbidx=contains(labelsT_t2c2,Jblocks_t2c2{bb});
        fprintf('    J contribution, %-15s (%2i cells): %8.2f (model avg %8.4f, data avg %8.4f) \n',Jblocks_t2c2{bb},nnz(bbidx),sum(((mvec_t2c2(bbidx)-tvec_t2c2(bbidx))./sqrt(diag(CoVar_t2c2(bbidx,bbidx)))).^2),mean(mvec_t2c2(bbidx)),mean(tvec_t2c2(bbidx)))
    end

    save(['./SavedOutput/Kaplan2012_Estimation_',tabT2,'col2.mat'],'EstimParams_t2c2','EstimParamsConfInts_t2c2','estsummary_t2c2','EstimParamNames_t2c2','timeestim_t2c2','nTargeted_t2c2','Jdiag_t2c2','Jdf_t2c2','Jpval_t2c2')

end % doPart(7)

%% Part 8: Table 2 column 3 -- means+variances+covariances, chi estimated
if doPart(8)==1
    load(['./SavedOutput/Kaplan2012_TargetMoments_PSID',cohortsuffix,'.mat'],'TargetMoments_PSID')
    load(['./SavedOutput/Kaplan2012_TargetMoments_CEX',cohortsuffix,'.mat'],'TargetMoments_CEX')
    load(['./SavedOutput/Kaplan2012_BootstrapMoments',cohortsuffix,'.mat'],'CoVarMatrixDataMomentsEstim','keptMaskEstim','reliableMaskEstim','estimmomentlabels')
    if usehbar~=1
        error('Kaplan2012: doPart(8) replicates Kaplan Table 2 column 3, the TIME-ENDOWMENT-SHOCK model: set usehbar=1')
    end

    estimstage_t2c3=3; % means + variances + the three covariances
    TargetMomentsEstim_t2c3=Kaplan2012_SelectEstimTargets(TargetMoments_PSID,TargetMoments_CEX,estimstage_t2c3,N_j,simoptions.nquantiles,Params.Jr-1);
    estimdata_t2c3.varlogc=TargetMoments_CEX.AgeConditionalStats.consumption.Variance(1:36);
    estimdata_t2c3.varlogh=TargetMoments_PSID.AgeConditionalStats.hoursworked.Variance(1:36);
    EstimCustomModelStats_t2c3=@(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions) ...
        Kaplan2012_EstimCustomStats(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions,estimdata_t2c3,estimstage_t2c3,'estimated');

    vfoptions_estim=vfoptions; vfoptions_estim.verbose=0;
    simoptions_estim=simoptions; simoptions_estim.verbose=0;
    ParametrizeParamsFn=@(P) Kaplan2012_PhiTransform(P,n_phi,n_alpha,alpha_dist,n_hbar,usehbar,Tauchen_q);

    % Start from the part-6 (means+variances, chi) estimates -- the covariance column re-estimates the
    % same variant on the larger moment set. When the Kaplan-start probe has run and found a better
    % basin (lower objective), start from the probe's estimates instead.
    if doPart(6)==0
        load(['./SavedOutput/Kaplan2012_Estimation_',tabT2,'col1.mat'],'EstimParams_t2c1','EstimParamNames_t2c1','estsummary_t2c1')
        if cohorteffects==0 && exist('./SavedOutput/Kaplan2012_Estimation_Table2col1_startKaplan.mat','file')==2
            load ./SavedOutput/Kaplan2012_Estimation_Table2col1_startKaplan.mat EstimParams_t2c1_sK estsummary_t2c1_sK
            dosecondstart_t2c1=1; % mirror the in-session flag so the comparison below runs either way
        end
    end
    if exist('dosecondstart_t2c1','var') && dosecondstart_t2c1==1 && estsummary_t2c1_sK.objectivefnval<estsummary_t2c1.objectivefnval
        fprintf('Part 8 start: using the part-6 Kaplan-start probe estimates (objective %.2f beats %.2f) \n',estsummary_t2c1_sK.objectivefnval,estsummary_t2c1.objectivefnval)
        EstimParams_t2c3start=EstimParams_t2c1_sK;
    else
        EstimParams_t2c3start=EstimParams_t2c1;
    end
    Params_t2c3=Params;
    for pp=1:length(EstimParamNames_t2c1)
        Params_t2c3.(EstimParamNames_t2c1{pp})=EstimParams_t2c3start.(EstimParamNames_t2c1{pp});
    end
    Params_t2c3.corr_hbar_phi=0; % variant definition
    if cohorteffects==1
        % Table 6 column 3: start from the year-effects Table 2 column 3 estimates instead. From the Table 6
        % column 1 point the 2026-11-26 run (job B1) stalled: lsqnonlin stopped on its step tolerance with the
        % estimates unchanged to four digits, where the year-effects column 3 moved CV[phi] 0.16->0.61 and
        % sigma 2.53->3.39 from its column 1 (and Kaplan's Table 6 moves CV 0.29->0.77). The Table 2 column 3
        % point already carries what the covariances identify.
        load('./SavedOutput/Kaplan2012_Estimation_Table2col3.mat','EstimParams_t2c3','EstimParamNames_t2c3')
        for pp=1:length(EstimParamNames_t2c3)
            Params_t2c3.(EstimParamNames_t2c3{pp})=EstimParams_t2c3.(EstimParamNames_t2c3{pp});
        end
        fprintf('Part 8 start (cohort effects): the year-effects Table 2 column 3 estimates \n')
    end

    EstimParamNames_t2c3={'gamma','sigma','alowerbar','CVphipow','beta','Ephipow','sig2c','sig2h','chi'};
    estimoptions_t2c3=struct();
    estimoptions_t2c3.verbose=1;
    estimoptions_t2c3.constrainpositive={'sigma','CVphipow','Ephipow','sig2c','sig2h'};
    estimoptions_t2c3.constrain0to1={'beta'};
    estimoptions_t2c3.constrainAtoB={'gamma','alowerbar','chi'};
    estimoptions_t2c3.constrainAtoBlimits.gamma=[1.05,5];
    estimoptions_t2c3.constrainAtoBlimits.alowerbar=[a_grid(1),0];
    estimoptions_t2c3.constrainAtoBlimits.chi=[-1.999,0.999];
    estimoptions_t2c3.CustomModelStats=EstimCustomModelStats_t2c3;
    estimoptions_t2c3.CustomModelStats_usergrids=1;

    targetvec_t2c3=SetupTargetMoments_FHorz(TargetMomentsEstim_t2c3,FnsToEvaluate,1,N_j,simoptions,Names_i);
    nTargeted_t2c3=sum(~isnan(targetvec_t2c3));
    if ~isequal(~isnan(targetvec_t2c3),keptMaskEstim(1:length(targetvec_t2c3)))
        error('Kaplan2012: the estimation targets'' NaN pattern differs from the bootstrap layout (Kaplan2012_BootstrapMoments.mat is stale -- rerun Kaplan2012_BootstrapMoments)')
    end
    CoVar_t2c3=CoVarMatrixDataMomentsEstim(1:nTargeted_t2c3,1:nTargeted_t2c3);
    wdiag_t2c3=1./diag(CoVar_t2c3);
    wdiag_t2c3(~reliableMaskEstim(1:nTargeted_t2c3))=0;
    labels_t2c3=estimmomentlabels(keptMaskEstim);
    p75idx_t2c3=find(contains(labels_t2c3(1:nTargeted_t2c3),'QuantileCutoffs'));
    wdiag_t2c3(p75idx_t2c3)=100*wdiag_t2c3(p75idx_t2c3);
    WeightingMatrix_t2c3=diag(wdiag_t2c3);

    estimtimer=tic;
    [EstimParams_t2c3,EstimParamsConfInts_t2c3,estsummary_t2c3]=EstimateLifeCycleModel_PType_MethodOfMoments(EstimParamNames_t2c3,TargetMomentsEstim_t2c3,WeightingMatrix_t2c3,CoVar_t2c3,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,ReturnFn,Params_t2c3,DiscountFactorParamNames,jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,ParametrizeParamsFn,FnsToEvaluate,estimoptions_t2c3,vfoptions_estim,simoptions_estim);
    timeestim_t2c3=toc(estimtimer);

    fprintf('GMM estimation, Kaplan Table 2 column 3 (hbar model, +covariances, chi estimated, %i moments) done in %.1f hours \n',nTargeted_t2c3,timeestim_t2c3/3600)
    fprintf('  (Kaplan comparison values: gamma=2.24, sigma=2.41, CVphipow=0.80, alowerbar=-0.17, sig2h=0.00, sig2c=0.06, chi=-0.08; his overid p-value is 0.00 -- rejected, but the covariance fit improves) \n')
    for pp=1:length(EstimParamNames_t2c3)
        fprintf('  %-10s = %10.4f  (90%% CI: %10.4f to %10.4f) \n',EstimParamNames_t2c3{pp},EstimParams_t2c3.(EstimParamNames_t2c3{pp}),EstimParamsConfInts_t2c3.(EstimParamNames_t2c3{pp})(1),EstimParamsConfInts_t2c3.(EstimParamNames_t2c3{pp})(2))
    end
    fprintf('  [alowerbar in average-annualized-wage units, Kaplan''s Table-2 unit: %8.4f (90%% CI: %8.4f to %8.4f)] \n',EstimParams_t2c3.alowerbar/Params.avgannualizedwage,EstimParamsConfInts_t2c3.alowerbar(1)/Params.avgannualizedwage,EstimParamsConfInts_t2c3.alowerbar(2)/Params.avgannualizedwage)

    mvec_t2c3=estsummary_t2c3.currentmomentvec(:); tvec_t2c3=estsummary_t2c3.targetmomentvec(:);
    Jdiag_t2c3=sum(((mvec_t2c3-tvec_t2c3)./sqrt(diag(CoVar_t2c3))).^2);
    Jdf_t2c3=nTargeted_t2c3-length(EstimParamNames_t2c3);
    Jpval_t2c3=1-gammainc(Jdiag_t2c3/2,Jdf_t2c3/2);
    fprintf('  J-statistic (diagonal weights, p75 factor undone): %.2f vs chi2(%i), p-value %.4f (Kaplan: p=0.00) \n',Jdiag_t2c3,Jdf_t2c3,Jpval_t2c3)
    labelsT_t2c3=labels_t2c3(1:nTargeted_t2c3);
    Jblocks_t2c3={'loghoursworked','QuantileCutoffs','cons_slope','varlogc','varlogh','covwh','covcw','covch'};
    for bb=1:length(Jblocks_t2c3)
        bbidx=contains(labelsT_t2c3,Jblocks_t2c3{bb});
        fprintf('    J contribution, %-15s (%2i cells): %8.2f (model avg %8.4f, data avg %8.4f) \n',Jblocks_t2c3{bb},nnz(bbidx),sum(((mvec_t2c3(bbidx)-tvec_t2c3(bbidx))./sqrt(diag(CoVar_t2c3(bbidx,bbidx)))).^2),mean(mvec_t2c3(bbidx)),mean(tvec_t2c3(bbidx)))
    end

    save(['./SavedOutput/Kaplan2012_Estimation_',tabT2,'col3.mat'],'EstimParams_t2c3','EstimParamsConfInts_t2c3','estsummary_t2c3','EstimParamNames_t2c3','timeestim_t2c3','nTargeted_t2c3','Jdiag_t2c3','Jdf_t2c3','Jpval_t2c3')

end % doPart(8)

%% Part 9: Table 2 column 4 -- means+variances+covariances, lazy types (chi=0, correlation estimated)
if doPart(9)==1
    load(['./SavedOutput/Kaplan2012_TargetMoments_PSID',cohortsuffix,'.mat'],'TargetMoments_PSID')
    load(['./SavedOutput/Kaplan2012_TargetMoments_CEX',cohortsuffix,'.mat'],'TargetMoments_CEX')
    load(['./SavedOutput/Kaplan2012_BootstrapMoments',cohortsuffix,'.mat'],'CoVarMatrixDataMomentsEstim','keptMaskEstim','reliableMaskEstim','estimmomentlabels')
    if usehbar~=1
        error('Kaplan2012: doPart(9) replicates Kaplan Table 2 column 4, the TIME-ENDOWMENT-SHOCK model: set usehbar=1')
    end

    estimstage_t2c4=3; % means + variances + the three covariances
    TargetMomentsEstim_t2c4=Kaplan2012_SelectEstimTargets(TargetMoments_PSID,TargetMoments_CEX,estimstage_t2c4,N_j,simoptions.nquantiles,Params.Jr-1);
    estimdata_t2c4.varlogc=TargetMoments_CEX.AgeConditionalStats.consumption.Variance(1:36);
    estimdata_t2c4.varlogh=TargetMoments_PSID.AgeConditionalStats.hoursworked.Variance(1:36);
    EstimCustomModelStats_t2c4=@(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions) ...
        Kaplan2012_EstimCustomStats(V,Policy,StationaryDist,Parameters,FnsToEvaluate,n_d,n_a,n_z,N_j,Names_i,d_grid,a_grid,z_gridvals_J,pi_z_J,caliboptions,vfoptions,simoptions,estimdata_t2c4,estimstage_t2c4,'estimated');

    vfoptions_estim=vfoptions; vfoptions_estim.verbose=0;
    simoptions_estim=simoptions; simoptions_estim.verbose=0;
    ParametrizeParamsFn=@(P) Kaplan2012_PhiTransform(P,n_phi,n_alpha,alpha_dist,n_hbar,usehbar,Tauchen_q);

    % Start from the part-7 (means+variances, lazy types) estimates
    if doPart(7)==0
        load(['./SavedOutput/Kaplan2012_Estimation_',tabT2,'col2.mat'],'EstimParams_t2c2','EstimParamNames_t2c2')
    end
    Params_t2c4=Params;
    for pp=1:length(EstimParamNames_t2c2)
        Params_t2c4.(EstimParamNames_t2c2{pp})=EstimParams_t2c2.(EstimParamNames_t2c2{pp});
    end
    Params_t2c4.chi=0; % variant definition
    if cohorteffects==1
        % Table 6 column 4: start from the year-effects Table 2 column 4 estimates instead, for the reason given
        % in part 8 (from the column 1/2 point, the covariance re-estimation stalls under cohort effects)
        load('./SavedOutput/Kaplan2012_Estimation_Table2col4.mat','EstimParams_t2c4','EstimParamNames_t2c4')
        for pp=1:length(EstimParamNames_t2c4)
            Params_t2c4.(EstimParamNames_t2c4{pp})=EstimParams_t2c4.(EstimParamNames_t2c4{pp});
        end
        fprintf('Part 9 start (cohort effects): the year-effects Table 2 column 4 estimates \n')
    end

    EstimParamNames_t2c4={'gamma','sigma','alowerbar','CVphipow','beta','Ephipow','sig2c','sig2h','corr_hbar_phi'};
    estimoptions_t2c4=struct();
    estimoptions_t2c4.verbose=1;
    estimoptions_t2c4.constrainpositive={'sigma','CVphipow','Ephipow','sig2c','sig2h'};
    estimoptions_t2c4.constrain0to1={'beta'};
    estimoptions_t2c4.constrainAtoB={'gamma','alowerbar','corr_hbar_phi'};
    estimoptions_t2c4.constrainAtoBlimits.gamma=[1.05,5];
    estimoptions_t2c4.constrainAtoBlimits.alowerbar=[a_grid(1),0];
    estimoptions_t2c4.constrainAtoBlimits.corr_hbar_phi=[-1,2];
    estimoptions_t2c4.CustomModelStats=EstimCustomModelStats_t2c4;
    estimoptions_t2c4.CustomModelStats_usergrids=1;

    targetvec_t2c4=SetupTargetMoments_FHorz(TargetMomentsEstim_t2c4,FnsToEvaluate,1,N_j,simoptions,Names_i);
    nTargeted_t2c4=sum(~isnan(targetvec_t2c4));
    if ~isequal(~isnan(targetvec_t2c4),keptMaskEstim(1:length(targetvec_t2c4)))
        error('Kaplan2012: the estimation targets'' NaN pattern differs from the bootstrap layout (Kaplan2012_BootstrapMoments.mat is stale -- rerun Kaplan2012_BootstrapMoments)')
    end
    CoVar_t2c4=CoVarMatrixDataMomentsEstim(1:nTargeted_t2c4,1:nTargeted_t2c4);
    wdiag_t2c4=1./diag(CoVar_t2c4);
    wdiag_t2c4(~reliableMaskEstim(1:nTargeted_t2c4))=0;
    labels_t2c4=estimmomentlabels(keptMaskEstim);
    p75idx_t2c4=find(contains(labels_t2c4(1:nTargeted_t2c4),'QuantileCutoffs'));
    wdiag_t2c4(p75idx_t2c4)=100*wdiag_t2c4(p75idx_t2c4);
    WeightingMatrix_t2c4=diag(wdiag_t2c4);

    % domainestimation_t2c4=0 reuses the saved column-4 result instead of re-running it, for a run that only needs
    % the rho>=0 version below (set 0 for the 2026-11-29 job; Table 6 column 4 ran in job B2, 2026-11-28)
    domainestimation_t2c4=0;
    if domainestimation_t2c4==0
        load(['./SavedOutput/Kaplan2012_Estimation_',tabT2,'col4.mat'],'EstimParams_t2c4','EstimParamsConfInts_t2c4','estsummary_t2c4','timeestim_t2c4','Jdiag_t2c4','Jdf_t2c4','Jpval_t2c4')
        fprintf('Part 9: main estimation skipped, loaded the saved %s column 4 (objective %.2f, rho %.4f) \n',tabT2,estsummary_t2c4.objectivefnval,EstimParams_t2c4.corr_hbar_phi)
    else
    estimtimer=tic;
    [EstimParams_t2c4,EstimParamsConfInts_t2c4,estsummary_t2c4]=EstimateLifeCycleModel_PType_MethodOfMoments(EstimParamNames_t2c4,TargetMomentsEstim_t2c4,WeightingMatrix_t2c4,CoVar_t2c4,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,ReturnFn,Params_t2c4,DiscountFactorParamNames,jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,ParametrizeParamsFn,FnsToEvaluate,estimoptions_t2c4,vfoptions_estim,simoptions_estim);
    timeestim_t2c4=toc(estimtimer);

    fprintf('GMM estimation, Kaplan Table 2 column 4 (hbar model, +covariances, lazy types, %i moments) done in %.1f hours \n',nTargeted_t2c4,timeestim_t2c4/3600)
    fprintf('  (Kaplan comparison values: gamma=2.49, sigma=3.05, CVphipow=0.77, alowerbar=-0.19, sig2h=0.00, sig2c=0.06, rho=0.24; his overid p-value is 0.00 -- rejected, but the covariance fit improves) \n')
    for pp=1:length(EstimParamNames_t2c4)
        fprintf('  %-14s = %10.4f  (90%% CI: %10.4f to %10.4f) \n',EstimParamNames_t2c4{pp},EstimParams_t2c4.(EstimParamNames_t2c4{pp}),EstimParamsConfInts_t2c4.(EstimParamNames_t2c4{pp})(1),EstimParamsConfInts_t2c4.(EstimParamNames_t2c4{pp})(2))
    end
    fprintf('  [alowerbar in average-annualized-wage units, Kaplan''s Table-2 unit: %8.4f (90%% CI: %8.4f to %8.4f)] \n',EstimParams_t2c4.alowerbar/Params.avgannualizedwage,EstimParamsConfInts_t2c4.alowerbar(1)/Params.avgannualizedwage,EstimParamsConfInts_t2c4.alowerbar(2)/Params.avgannualizedwage)

    mvec_t2c4=estsummary_t2c4.currentmomentvec(:); tvec_t2c4=estsummary_t2c4.targetmomentvec(:);
    Jdiag_t2c4=sum(((mvec_t2c4-tvec_t2c4)./sqrt(diag(CoVar_t2c4))).^2);
    Jdf_t2c4=nTargeted_t2c4-length(EstimParamNames_t2c4);
    Jpval_t2c4=1-gammainc(Jdiag_t2c4/2,Jdf_t2c4/2);
    fprintf('  J-statistic (diagonal weights, p75 factor undone): %.2f vs chi2(%i), p-value %.4f (Kaplan: p=0.00) \n',Jdiag_t2c4,Jdf_t2c4,Jpval_t2c4)
    labelsT_t2c4=labels_t2c4(1:nTargeted_t2c4);
    Jblocks_t2c4={'loghoursworked','QuantileCutoffs','cons_slope','varlogc','varlogh','covwh','covcw','covch'};
    for bb=1:length(Jblocks_t2c4)
        bbidx=contains(labelsT_t2c4,Jblocks_t2c4{bb});
        fprintf('    J contribution, %-15s (%2i cells): %8.2f (model avg %8.4f, data avg %8.4f) \n',Jblocks_t2c4{bb},nnz(bbidx),sum(((mvec_t2c4(bbidx)-tvec_t2c4(bbidx))./sqrt(diag(CoVar_t2c4(bbidx,bbidx)))).^2),mean(mvec_t2c4(bbidx)),mean(tvec_t2c4(bbidx)))
    end

    save(['./SavedOutput/Kaplan2012_Estimation_',tabT2,'col4.mat'],'EstimParams_t2c4','EstimParamsConfInts_t2c4','estsummary_t2c4','EstimParamNames_t2c4','timeestim_t2c4','nTargeted_t2c4','Jdiag_t2c4','Jdf_t2c4','Jpval_t2c4')
    end % domainestimation_t2c4

    %% Version with rho>=0 (cohort effects, Table 6 column 4)
    % Unrestricted, our Table 6 column 4 puts rho=corr_hbar_phi at -0.60 (CI -0.75 to -0.45), where Kaplan's is
    % 0.04: high-disutility types LESS exposed to time-endowment shocks, the opposite of his lazy-types story.
    % This re-estimates the column with rho restricted to [0,2] (Kaplan's box is [-1,2]), everything else as
    % in the column, starting from our column-4 estimates with rho at his 0.04 (strictly inside the box).
    dorhononneg_t2c4=0;
    if cohorteffects==1
        dorhononneg_t2c4=1;
    end
    if dorhononneg_t2c4==1
        Params_t2c4_rho0=Params_t2c4;
        for pp=1:length(EstimParamNames_t2c4)
            Params_t2c4_rho0.(EstimParamNames_t2c4{pp})=EstimParams_t2c4.(EstimParamNames_t2c4{pp});
        end
        Params_t2c4_rho0.corr_hbar_phi=0.04;
        estimoptions_t2c4_rho0=estimoptions_t2c4;
        estimoptions_t2c4_rho0.constrainAtoBlimits.corr_hbar_phi=[0,2];
        estimtimer=tic;
        [EstimParams_t2c4_rho0,EstimParamsConfInts_t2c4_rho0,estsummary_t2c4_rho0]=EstimateLifeCycleModel_PType_MethodOfMoments(EstimParamNames_t2c4,TargetMomentsEstim_t2c4,WeightingMatrix_t2c4,CoVar_t2c4,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,ReturnFn,Params_t2c4_rho0,DiscountFactorParamNames,jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,ParametrizeParamsFn,FnsToEvaluate,estimoptions_t2c4_rho0,vfoptions_estim,simoptions_estim);
        timeestim_t2c4_rho0=toc(estimtimer);
        fprintf('GMM estimation, %s column 4 with rho>=0 done in %.1f hours \n',tabT2,timeestim_t2c4_rho0/3600)
        for pp=1:length(EstimParamNames_t2c4)
            fprintf('  %-14s = %10.4f  (90%% CI: %10.4f to %10.4f)  [unrestricted: %10.4f] \n',EstimParamNames_t2c4{pp},EstimParams_t2c4_rho0.(EstimParamNames_t2c4{pp}),EstimParamsConfInts_t2c4_rho0.(EstimParamNames_t2c4{pp})(1),EstimParamsConfInts_t2c4_rho0.(EstimParamNames_t2c4{pp})(2),EstimParams_t2c4.(EstimParamNames_t2c4{pp}))
        end
        fprintf('  [alowerbar in average-annualized-wage units: %8.4f] \n',EstimParams_t2c4_rho0.alowerbar/Params.avgannualizedwage)
        mvec_t2c4_rho0=estsummary_t2c4_rho0.currentmomentvec(:); tvec_t2c4_rho0=estsummary_t2c4_rho0.targetmomentvec(:);
        Jdiag_t2c4_rho0=sum(((mvec_t2c4_rho0-tvec_t2c4_rho0)./sqrt(diag(CoVar_t2c4))).^2);
        Jpval_t2c4_rho0=1-gammainc(Jdiag_t2c4_rho0/2,Jdf_t2c4/2);
        fprintf('  J-statistic (diagonal weights, p75 factor undone): %.2f vs chi2(%i), p-value %.4f; weighted objective %.2f (unrestricted: J %.2f, objective %.2f) \n',Jdiag_t2c4_rho0,Jdf_t2c4,Jpval_t2c4_rho0,estsummary_t2c4_rho0.objectivefnval,Jdiag_t2c4,estsummary_t2c4.objectivefnval)
        labelsT_t2c4=labels_t2c4(1:nTargeted_t2c4);
        Jblocks_t2c4={'loghoursworked','QuantileCutoffs','cons_slope','varlogc','varlogh','covwh','covcw','covch'};
        for bb=1:length(Jblocks_t2c4)
            bbidx=contains(labelsT_t2c4,Jblocks_t2c4{bb});
            fprintf('    J contribution, %-15s (%2i cells): %8.2f (model avg %8.4f, data avg %8.4f) \n',Jblocks_t2c4{bb},nnz(bbidx),sum(((mvec_t2c4_rho0(bbidx)-tvec_t2c4_rho0(bbidx))./sqrt(diag(CoVar_t2c4(bbidx,bbidx)))).^2),mean(mvec_t2c4_rho0(bbidx)),mean(tvec_t2c4_rho0(bbidx)))
        end
        save(['./SavedOutput/Kaplan2012_Estimation_',tabT2,'col4_rhononneg.mat'],'EstimParams_t2c4_rho0','EstimParamsConfInts_t2c4_rho0','estsummary_t2c4_rho0','EstimParamNames_t2c4','timeestim_t2c4_rho0','Jdiag_t2c4_rho0','Jpval_t2c4_rho0')
    end % dorhononneg_t2c4

end % doPart(9)

%% Model-fit outputs at the Table-1-column-1 champion
% Solves the model once at the champion estimates and produces the write-up inputs: (i) the model life-
% cycle profiles for the Figures 1-2 overlay (saved to Kaplan2012_ModelFit_Table1col1.mat, which
% Kaplan2012_Figures picks up, then the figures are redrawn); (ii) a refresh of the multicollinearity-check
% appendix numbers AT THE CHAMPION. Independent of the other parts (sets its own Params copy).
dofitoutputs=0; % done (Oct-23 run: fit profiles, multicollinearity refresh at the champion);
% turn back on to regenerate after any change to the champion estimates
if dofitoutputs==1
    Params_fit=Params;
    Params_fit.gamma=1.1468;
    Params_fit.sigma=3.0303;
    Params_fit.alowerbar=-3.2072;
    Params_fit.CVphipow=0.2251;
    Params_fit.beta=0.9939;
    Params_fit.Ephipow=4.5564;
    Params_fit=Kaplan2012_PhiTransform(Params_fit,n_phi,n_alpha,alpha_dist,n_hbar,usehbar,Tauchen_q); % re-derive the phi-dependent objects at the champion
    vfoptions_fit=vfoptions; vfoptions_fit.verbose=0;
    simoptions_fit=simoptions; simoptions_fit.verbose=0;
    [~,Policy_fit]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,ReturnFn,Params_fit,DiscountFactorParamNames,vfoptions_fit);
    StationaryDist_fit=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,Policy_fit,n_d,n_a,n_s,N_j,Names_i,pi_s,Params_fit,simoptions_fit);
    simoptions_fitstats=simoptions_fit;
    simoptions_fitstats.whichstats=[1,0,1,0,0,2,0]; % Mean, Variance, QuantileCutoffs (fast version)
    ACS_fit=LifeCycleProfiles_FHorz_Case1_PType(StationaryDist_fit,Policy_fit,FnsToEvaluate,Params_fit,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,simoptions_fitstats);
    ModelFit=struct();
    ModelFit.label='Table 1 column 1 (run-10 champion, 2026-10-20)';
    ModelFit.meanlogcons=gather(ACS_fit.logcons.Mean(1:36));
    ModelFit.varlogcons=gather(ACS_fit.logcons.Variance(1:36));
    ModelFit.meanloghours=gather(ACS_fit.hpos.loghoursworked.Mean(1:36));
    ModelFit.varloghours=gather(ACS_fit.hpos.loghoursworked.Variance(1:36));
    ModelFit.p75=gather(ACS_fit.AssetsNorm.QuantileCutoffs(1+round(0.75*simoptions.nquantiles),Params_fit.Jr-1));
    ModelFit.paramnames={'gamma','sigma','alowerbar','CVphipow','beta','Ephipow'};
    ModelFit.paramvalues=[Params_fit.gamma,Params_fit.sigma,Params_fit.alowerbar,Params_fit.CVphipow,Params_fit.beta,Params_fit.Ephipow];
    save ./SavedOutput/Kaplan2012_ModelFit_Table1col1.mat ModelFit
    fprintf('Model fit at the champion: p75 %.3f (data 3.689), mean log hours avg %.3f (data 7.705) \n',ModelFit.p75,mean(ModelFit.meanloghours))

    % Redraw the figures, now with the model overlay
    Kaplan2012_Figures


    % Refresh the multicollinearity-check appendix numbers at the champion (the archived ones predate the
    % asset-grid units fix). The check script works off the workspace Params, so swap it in and back.
    docheckmulticollinearity_fit=1;
    if docheckmulticollinearity_fit==1
        Params_prefitbackup=Params;
        Params=Params_fit; %#ok<NASGU> (read from the workspace by the check script on the next line)
        Kaplan2012_CheckMulticollinearityClaim
        Params=Params_prefitbackup;
    end
end % dofitoutputs

%% Model-fit outputs at the Table-2 estimates (Kaplan Figures 5-9)
% Solves the time-endowment-shock model once at each of the four Table-2 estimates (the saved
% Kaplan2012_Estimation_Table2col1..4.mat) and saves, per column, Kaplan2012_ModelFit_Table2col<c>.mat:
% (i) all stage-3 CustomModelStats (cons_slope, varlogc, varlogh, covwh, covcw, covch -- for columns 1-2
% the covariances are untargeted, the solid line of his Figure 7); (ii) the wealth-distribution profiles of
% his Figure 9 (fraction with assets<=0, var log assets|assets>0, cov of log assets with log wage and with
% log hours|assets>0 & working, Gini of assets); (iii) the intensive/extensive-margin profiles of his
% Figure 8 (var log hbar, var log h, cov log h, log hbar | working). Then redraws the figures
% (Kaplan2012_FiguresTable2). Figures 5-6 and the column-3 line of Figure 7 need only the saved estimation
% outputs; this block adds the rest. Independent of the other parts (sets its own Params copy).
dofitoutputs_t2=0; % done 2026-11-06 (ModelFit_Table2col1..4.mat saved); requires usehbar=1 and the four Table-2 estimation mats; ~4 model solves
if dofitoutputs_t2==1
    if usehbar~=1
        error('Kaplan2012: dofitoutputs_t2 evaluates the TIME-ENDOWMENT-SHOCK model of Table 2: set usehbar=1')
    end
    load ./SavedOutput/Kaplan2012_TargetMoments_PSID.mat TargetMoments_PSID
    load ./SavedOutput/Kaplan2012_TargetMoments_CEX.mat TargetMoments_CEX
    estimdata_fitt2.varlogc=TargetMoments_CEX.AgeConditionalStats.consumption.Variance(1:36);
    estimdata_fitt2.varlogh=TargetMoments_PSID.AgeConditionalStats.hoursworked.Variance(1:36);

    % FnsToEvaluate for the Figure 8-9 profiles (h is the intensive margin, hbar the extensive one)
    FnsToEvaluate_fitt2w=struct();
    FnsToEvaluate_fitt2w.azeroneg = @(h,aprime,a,z,hbar,epsilon) (a<=0);
    FnsToEvaluate_fitt2w.Assets = @(h,aprime,a,z,hbar,epsilon) a;
    FnsToEvaluate_fitt2l=struct();
    FnsToEvaluate_fitt2l.logassets = @(h,aprime,a,z,hbar,epsilon) log(a*(a>0)+(a<=0)); % only used under the a>0 restrictions; a<=0 maps to log(1)=0 so the GPU log never sees a negative argument
    FnsToEvaluate_fitt2l.logwage = FnsToEvaluate.logwage;
    FnsToEvaluate_fitt2l.loghoursworked = FnsToEvaluate.loghoursworked;
    FnsToEvaluate_fitt2m=struct();
    FnsToEvaluate_fitt2m.loghbar = @(h,aprime,a,z,hbar,epsilon) log(hbar);
    FnsToEvaluate_fitt2m.logh = @(h,aprime,a,z,hbar,epsilon) log(h+(h<=0)); % only evaluated under hpos

    for cc=1:4
        estmat_fitt2=load(sprintf('./SavedOutput/Kaplan2012_Estimation_Table2col%i.mat',cc));
        EstimParams_fitt2=estmat_fitt2.(sprintf('EstimParams_t2c%i',cc));
        EstimParamNames_fitt2=estmat_fitt2.(sprintf('EstimParamNames_t2c%i',cc));
        estsummary_fitt2=estmat_fitt2.(sprintf('estsummary_t2c%i',cc));
        Params_fitt2=Params;
        for pp=1:length(EstimParamNames_fitt2)
            Params_fitt2.(EstimParamNames_fitt2{pp})=EstimParams_fitt2.(EstimParamNames_fitt2{pp});
        end
        if cc==1 || cc==3
            Params_fitt2.corr_hbar_phi=0; % chi variant
        else
            Params_fitt2.chi=0; % lazy-types variant
        end
        Params_fitt2=Kaplan2012_PhiTransform(Params_fitt2,n_phi,n_alpha,alpha_dist,n_hbar,usehbar,Tauchen_q);
        vfoptions_fitt2=vfoptions; vfoptions_fitt2.verbose=0;
        simoptions_fitt2=simoptions; simoptions_fitt2.verbose=0;
        if isfield(simoptions_fitt2,'whichcombos')
            simoptions_fitt2=rmfield(simoptions_fitt2,'whichcombos');
        end
        [V_fitt2,Policy_fitt2]=ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,ReturnFn,Params_fitt2,DiscountFactorParamNames,vfoptions_fitt2);
        StationaryDist_fitt2=StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,Policy_fitt2,n_d,n_a,n_s,N_j,Names_i,pi_s,Params_fitt2,simoptions_fitt2);

        ModelFit_t2=struct();
        ModelFit_t2.label=sprintf('Table 2 column %i',cc);
        % (i) all stage-3 moments, exactly as the estimation computes them (sig2c/sig2h at their estimates)
        CMS_fitt2=Kaplan2012_EstimCustomStats(V_fitt2,Policy_fitt2,StationaryDist_fitt2,Params_fitt2,FnsToEvaluate,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,[],vfoptions_fitt2,simoptions_fitt2,estimdata_fitt2,3,'estimated');
        ModelFit_t2.cons_slope=CMS_fitt2.cons_slope;
        ModelFit_t2.varlogc=CMS_fitt2.varlogc;
        ModelFit_t2.varlogh=CMS_fitt2.varlogh;
        ModelFit_t2.covwh=CMS_fitt2.covwh;
        ModelFit_t2.covcw=CMS_fitt2.covcw;
        ModelFit_t2.covch=CMS_fitt2.covch;
        % Check: the targeted blocks must reproduce the estimation's own final moment vector
        mvec_fitt2=estsummary_fitt2.currentmomentvec(:);
        cmsvec_fitt2=[ModelFit_t2.cons_slope(:);ModelFit_t2.varlogc(:);ModelFit_t2.varlogh(:);ModelFit_t2.covwh(:);ModelFit_t2.covcw(:);ModelFit_t2.covch(:)];
        nT_fitt2=length(mvec_fitt2)-37; % the CustomModelStats cells of the targeted vector (after 36 hours means + p75)
        fprintf('Table 2 column %i fit: max abs gap to the estimation''s final model moments = %.2e (should be ~0) \n',cc,max(abs(cmsvec_fitt2(1:nT_fitt2)-mvec_fitt2(38:end))))

        % (ii) Figure 9: wealth distribution by age
        simoptions_fitt2w=simoptions_fitt2;
        if isfield(simoptions_fitt2w,'conditionalrestrictions')
            simoptions_fitt2w=rmfield(simoptions_fitt2w,'conditionalrestrictions');
        end
        simoptions_fitt2w.whichstats=[1,0,0,3,0,0,0]; % Mean; Gini only (no Lorenz curve)
        ACS_fitt2w=LifeCycleProfiles_FHorz_Case1_PType(StationaryDist_fitt2,Policy_fitt2,FnsToEvaluate_fitt2w,Params_fitt2,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,simoptions_fitt2w);
        ModelFit_t2.fraczeroneg=gather(ACS_fitt2w.azeroneg.Mean(1:36));
        ModelFit_t2.giniassets=gather(ACS_fitt2w.Assets.Gini(1:36)); % NaN: the toolkit Gini is undefined when some values are negative, and model assets go below zero (reported as such in the write-up)
        simoptions_fitt2l=simoptions_fitt2w;
        simoptions_fitt2l.conditionalrestrictions.apos = @(h,aprime,a,z,hbar,epsilon) (a>0);
        simoptions_fitt2l.whichstats=[1,0,1,0,0,0,0]; % Mean and Variance
        FnsToEvaluate_fitt2a=struct(); FnsToEvaluate_fitt2a.logassets=FnsToEvaluate_fitt2l.logassets;
        ACS_fitt2l=LifeCycleProfiles_FHorz_Case1_PType(StationaryDist_fitt2,Policy_fitt2,FnsToEvaluate_fitt2a,Params_fitt2,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,simoptions_fitt2l);
        ModelFit_t2.varlogassets=gather(ACS_fitt2l.apos.logassets.Variance(1:36));
        simoptions_fitt2c=simoptions_fitt2w;
        simoptions_fitt2c.conditionalrestrictions.aposhpos = @(h,aprime,a,z,hbar,epsilon) (a>0)*(h*hbar>0);
        ACCS_fitt2l=EvalFnOnAgentDist_AgeConditionalStats_CrossSectionCovarCorr_FHorz_PType(StationaryDist_fitt2,Policy_fitt2,FnsToEvaluate_fitt2l,Params_fitt2,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,simoptions_fitt2c);
        ModelFit_t2.covassetswage=gather(ACCS_fitt2l.aposhpos.logassets.CovarianceWith.logwage(1:36));
        ModelFit_t2.covassetshours=gather(ACCS_fitt2l.aposhpos.logassets.CovarianceWith.loghoursworked(1:36));

        % (iii) Figure 8: intensive (h) and extensive (hbar) margins, conditional on working
        simoptions_fitt2m=simoptions_fitt2w;
        simoptions_fitt2m.conditionalrestrictions.hpos = simoptions.conditionalrestrictions.hpos;
        simoptions_fitt2m.whichstats=[1,0,1,0,0,0,0]; % Mean and Variance
        ACS_fitt2m=LifeCycleProfiles_FHorz_Case1_PType(StationaryDist_fitt2,Policy_fitt2,FnsToEvaluate_fitt2m,Params_fitt2,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,simoptions_fitt2m);
        ModelFit_t2.varloghbar=gather(ACS_fitt2m.hpos.loghbar.Variance(1:36));
        ModelFit_t2.varlogh_intensive=gather(ACS_fitt2m.hpos.logh.Variance(1:36));
        ACCS_fitt2m=EvalFnOnAgentDist_AgeConditionalStats_CrossSectionCovarCorr_FHorz_PType(StationaryDist_fitt2,Policy_fitt2,FnsToEvaluate_fitt2m,Params_fitt2,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,simoptions_fitt2m);
        ModelFit_t2.covloghbarlogh=gather(ACCS_fitt2m.hpos.loghbar.CovarianceWith.logh(1:36));

        save(sprintf('./SavedOutput/Kaplan2012_ModelFit_Table2col%i.mat',cc),'ModelFit_t2')
        fprintf('Table 2 column %i fit: fraction assets<=0 avg %.3f, var log assets|a>0 avg %.3f, Gini avg %.3f, var log hbar avg %.4f \n',cc,mean(ModelFit_t2.fraczeroneg),mean(ModelFit_t2.varlogassets),mean(ModelFit_t2.giniassets),mean(ModelFit_t2.varloghbar))
    end

    % Redraw Kaplan Figures 5-9 with the model lines
    Kaplan2012_FiguresTable2
end % dofitoutputs_t2

%% Kaplan Tables 1-6 (except the figures-only ones)
% Writes ./SavedOutput/LatexInputs/Kaplan2012_Table1.tex and Kaplan2012_Table2.tex from the saved
% estimation results (all seven estimations, parts 3-9), Tables 3 and 4 from the data outputs, and Tables 5
% and 6 once the cohort-effects estimations have saved; needs no model solve, so it runs every time.
Kaplan2012_Tables

%% End of run
diary off
