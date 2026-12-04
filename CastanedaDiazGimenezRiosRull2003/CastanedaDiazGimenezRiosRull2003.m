% Replicates Castaneda, Diaz-Gimenez, and Rios-Rull (2003) - Accounting for the U.S. Earnings and Wealth Inequality (JPE)
% Tables 3-9 (benchmark) and 13-15 (no estate tax). Tables 10-12 are out of scope (the paper does not report the parameters
% or calibration weights of those alternative economies).
%
% Model: infinite-horizon dynasties.
%   Decisions: hours h (CDGRR2003 call it l), and end-of-period wealth atilde.
%   Endogenous state: wealth a, an inheritance asset, a'=aprimeFn(atilde,s,s'): the estate tax applies when a retiree dies and is
%      replaced by a working-age descendant (s>J, s'<=J; CDGRR2003 eqn 6).
%   Exogenous state: s, 8 states, joint age (working/retired) and endowment of efficiency labor units (J=4 of each).
%   No permanent types.
% General eqm: benchmark on (r,G), G is residual from the govt budget (CDGRR2003 fn 23); no estate tax on (r,a3) with G and omega
% at benchmark values (CDGRR2003 Sec VI).
% Departures from/readings of the paper (see the write-up): chi, G, a2 and zlowerbar of Table 3 are in units where e(2)=1, and
% are converted to the e(1)=1 units of Table 5 (see 'Units' below); omega is used as in eqns (5) and (10).
% e_40/20 and rho(f,s) of Table 6 are computed by simulation (user decision); everything else from the stationary agent distribution.
%
% Notation: h is hours worked, l is efficiency-unit hours (the reverse of CDGRR2003).

SkipGE=0 % Just a placeholder I am using to work on codes without rerunning the GE step.

doPart=[1,1];
% doPart(1): the replication: solve the stationary general eqm and create Tables 3-9 -> SavedOutput/CastanedaDiazGimenezRiosRull2003.mat, SavedOutput/CDGRR2003_BenchmarkTables.mat
% doPart(2): the replication: abolish estate taxation (Section VI), create Tables 13-15 [loads the benchmark saved by doPart(1)] -> SavedOutput/CastanedaDiazGimenezRiosRull2003_NoEstateTax.mat, SavedOutput/CDGRR2003_NoEstateTaxTables.mat

%% Run infrastructure (diary, paths, output folders)
% Record the full run (incl. any error) to CDGRR2003_Diary.txt, fresh each
% run (diary otherwise appends; if a run errors mid-way the diary stays on
% and captures the error, and the next run's header cleans up and restarts)
savename='CDGRR2003';

diary off
if exist(['./',savename,'_Diary.txt'],'file'), delete(['./',savename,'_Diary.txt']); end
diary(['./',savename,'_Diary.txt'])

% Subcodes (ReturnFn, ExogShockFn, aprimeFn, ConsumptionFn, IncomeTaxRevenueFn, Tables345, ...) live in ./CDGRR2003subcodes/;
% MATLAB does not search subfolders of the working directory, so put it on
% the path. Note this does NOT change cwd, so the './SavedOutput/...' paths
% still resolve to here.
addpath('./CDGRR2003subcodes');

% To run on server, we need to tell Matlab where to find VFI Toolkit
if exist('./VFIToolkit-matlab','dir'); addpath(genpath('./VFIToolkit-matlab/')); end

% Output folders
if ~exist('SavedOutput','dir'); mkdir('SavedOutput'); end
if ~exist('./SavedOutput/LatexInputs','dir'); mkdir('./SavedOutput/LatexInputs'); end

%% Set some basic variables

n_l=101;
n_k=1201;
n_z=8; % hardcoded, has to be 2*J
n_r=551; % Two General Eqm variables: interest rate r, government expenditure G.
% Note: d1 is l (labour supply), d2 is a (assets)

% vfoptions.gridinterplayer=1;
% vfoptions.ngridinterp=25; % # points on next period endogenous state, between every two consecutive points in the grid on the endogenous state
% simoptions.gridinterplayer=vfoptions.gridinterplayer;
% simoptions.ngridinterp=vfoptions.ngridinterp;
vfoptions=struct();

%% Parameters

Params.J=4;

% From Table 3
% Parameters
Params.beta=0.924; % Time discount factor
Params.sigma1=1.5; % Curvature of consumption
Params.sigma2=1.016; % Curvature of leisure
Params.chi=1.138; % Relative share of consumption and leisure
Params.elle=3.2; % Productive time
% Age and employment process
Params.p_eg=0.022; % Common probability of retiring
Params.p_gg=1-0.066; % 1 - p_gg = Common probability of dying
Params.phi1=0.969; % Earnings life cycle controller
Params.phi2=0.525; % Intergenerational earnings persistence controller
% Technology
Params.theta=0.376; % Capital share
Params.delta=0.059; % Capital depreciation rate
% Government Policy
Params.G=0.296; % Government expenditures % Note: G is not really a 'parameter', it is determined residually so as to balance the government budget balance which is a 'market clearance' condition
Params.omega=0.696; % Normalized transfers to retirees
Params.a0=0.258; % Income tax function parameters 1 of 4
Params.a1=0.768; % Income tax function parameters 2 of 4
Params.a2=0.491; % Income tax function parameters 3 of 4
Params.a3=0.144; % Income tax function parameters 4 of 4
Params.zlowerbar=14.101; % Estate tax function parameter: tax exempt level
Params.tauE=0.16; % Estate tax function parameter: marginal tax rate

% Process on exogenous shocks
% From Table 5
Params.e1=1; Params.e2=3.15; Params.e3=9.78; Params.e4=1061.00; % Params.e1=1 is a normalization.
% From Javiers codes they actually do the nomalization on e(2). So e1=1/e2; e3=e3/e2; e4=e4/e2; e2=1; %No longer need to do this.
% From Table 4 (the diagonal elements of Gamma_ee can be considered as residually determined to make each row of Gamma (Gamma_ee) add up to 1 (to 1-p_eg); 
%    in principle it doesn't matter which element in each row is residual, but from perspective of calibration it is easiest to 
%    use the diagonals to avoid contraint that they as transition probabilities they must be >=0 from binding)
Params.Gamma_ee_12=0.0114; Params.Gamma_ee_13=0.0039; Params.Gamma_ee_14=0.0001; % Params.Gamma_ee_11=0.9624;
Params.Gamma_ee_21=0.0307; Params.Gamma_ee_23=0.0037; Params.Gamma_ee_24=0;       % Params.Gamma_ee_22=0.9433;
Params.Gamma_ee_31=0.015;  Params.Gamma_ee_32=0.0043; Params.Gamma_ee_34=0.0002;  % Params.Gamma_ee_33=0.9582;
Params.Gamma_ee_41=0.1066; Params.Gamma_ee_42=0.0049; Params.Gamma_ee_43=0.0611;  % Params.Gamma_ee_44=0.8051;

% Units of the level-dependent parameters
% Table 5 reports e(s) normalized so e(1)=1, but CDGRR2003's own codes normalize e(2)=1, and the parameters of Table 3 that
% are in units of income (G, a2, and zlowerbar; the paper notes a2 and zlowerbar are pinned down by the level of output) are
% in those e(2)=1 units. [Evidence: solving the model in e(1)=1 units, with G determined residually, gives G=0.920=3.15*0.292,
% against G=0.296 in Table 3.] Moving from e(2)=1 to e(1)=1 units multiplies all incomes by lambda=e(2)=3.15, so
%    zlowerbar (a level of wealth) is multiplied by lambda,
%    a2 is multiplied by lambda^(-a1) [as then tau(lambda*y)=lambda*tau(y) in the income tax function a0*(y-(y^(-a1)+a2)^(-1/a1))+a3*y],
%    G is multiplied by lambda (G is anyway determined residually, below),
%    chi is multiplied by lambda^(1-sigma1) [utility of consumption c^(1-sigma1)/(1-sigma1) is in units of income, leisure is in
%       units of time, so u(lambda*c,ell-h)=lambda^(1-sigma1)*[c^(1-sigma1)/(1-sigma1)+chi*lambda^(sigma1-1)*(ell-h)^(1-sigma2)/(1-sigma2)];
%       the same preferences over (c,h) in e(1)=1 units need chi*lambda^(1-sigma1)].
% omega is left as in Table 3: multiplying it by lambda would give Tr/Y of roughly 11%, against 4.4% in Table 6, so omega is not
% in e(2)=1 units (with omega=0.696 the model gives Tr/Y=3.5%).
Params.unitsratio=Params.e2; % lambda, the ratio of e(1)=1 units to e(2)=1 units
Params.zlowerbar=Params.unitsratio*Params.zlowerbar;
Params.a2=(Params.unitsratio^(-Params.a1))*Params.a2;
Params.G=Params.unitsratio*Params.G;
Params.chi=(Params.unitsratio^(1-Params.sigma1))*Params.chi;


%% Create the grids

vfoptions.ExogShockFn=@(e2,e3,e4,J,p_eg,p_gg,phi1,phi2,Gamma_ee_12,Gamma_ee_13,Gamma_ee_14,Gamma_ee_21,Gamma_ee_23,Gamma_ee_24,Gamma_ee_31,Gamma_ee_32,Gamma_ee_34,Gamma_ee_41,Gamma_ee_42,Gamma_ee_43)...
    CDGRR2003_ExogShockFn(e2,e3,e4,J,p_eg,p_gg,phi1,phi2,Gamma_ee_12,Gamma_ee_13,Gamma_ee_14,Gamma_ee_21,Gamma_ee_23,Gamma_ee_24,Gamma_ee_31,Gamma_ee_32,Gamma_ee_34,Gamma_ee_41,Gamma_ee_42,Gamma_ee_43);
% Inputs are all things in parameter structure (in Params), and the output is [z_grid,pi_z];
simoptions.ExogShockFn=vfoptions.ExogShockFn;

% Evaluate vfoptions.ExogShockFn to create a copy of z_grid and pi_z (the following command is what the toolkit uses internally)
[z_grid,pi_z,~]=ExogShockSetup_InfHorz(n_z,[],[],Params,vfoptions,3,0);

% we later want to report the stationary distribution of the shocks
[~,~,~,gammastarfull]=MarkovChainMoments(z_grid,pi_z);

l_grid=linspace(0,Params.elle,n_l)';
k_grid=5000*(linspace(0,1,n_k).^3)'; % Upper limit 5000 is 5000/e(2)=1587 in the e(2)=1 units of CDGRR2003, just above their upper limit of 1500 (a max of 2500, i.e. 794 in their units, left mass at the top of the grid). The diary reports the mass near the top of the grid.
% The next line gives the values used by CDGRR2003
% k_grid=[0:0.02:1,1.05:0.05:2,2.1:0.1:10,10.5:0.5:100,104:4:1500]';
% n_k=length(k_grid);

% Bring model into the notational conventions used by the toolkit
d_grid=[l_grid; k_grid];
a_grid=k_grid;

n_d=[n_l,n_k];
n_a=n_k;

%% Setup for the interitance asset a'(d,z,z')

vfoptions.inheritanceasset=1;
vfoptions.aprimeFn=@(d,z,zprime,J,tauE,zlowerbar) CDGRR2003_aprimeFn(d,z,zprime,J,tauE,zlowerbar);
% Note: only the 'last' decision variable is input to aprimeFn

simoptions.inheritanceasset=vfoptions.inheritanceasset;
simoptions.aprimeFn=vfoptions.aprimeFn;
simoptions.d_grid=d_grid;
simoptions.a_grid=a_grid;
simoptions.z_grid=z_grid;

%% Setup return fn
DiscountFactorParamNames={'beta'};

ReturnFn=@(l, kprime, k, z,r,sigma1,sigma2,chi,elle,theta,delta,e1,e2,e3,e4,omega,a0,a1,a2,a3)... 
    CastanedaDiazGimenezRiosRull2003_ReturnFn(l, kprime, k, z,r,sigma1,sigma2,chi,elle,theta,delta,e1,e2,e3,e4,omega,a0,a1,a2,a3);


%% Set up for stationary general eqm
% Government expenditure G is determined residually from the government budget constraint (CDGRR2003, footnote 23), given
% the income tax function (a0,a1,a2,a3 all at their Table 3 values). [a3 was chosen in the calibration so that the budget
% balances with G at its target; given the calibrated a3, solving the steady state means finding r and G.]
% (The Table 3 value of G, converted to e(1)=1 units above, is the initial guess.)
GEPriceParamNames={'r','G'};
Params.r=0.045; % initial guess

FnsToEvaluate.K = @(h,kprime,k,s) k; % K
FnsToEvaluate.L = @(h,kprime,k,s,e1,e2,e3,e4) h*(e1*(s==1)+e2*(s==2)+e3*(s==3)+e4*(s==4)); % Efficiency hours worked: L
FnsToEvaluate.IncomeTaxRevenue = @(h,kprime,k,s,J,r,theta,delta,omega,e1,e2,e3,e4,a0,a1,a2,a3) CDGRR2003_IncomeTaxRevenueFn(h,kprime,k,s,J,r,theta,delta,omega,e1,e2,e3,e4,a0,a1,a2,a3);
FnsToEvaluate.Pensions = @(h,kprime,k,s,J,omega) omega*(s>J); % If you are retired you earn pension omega (otherwise it is zero).
FnsToEvaluate.EstateTaxRevenue  = @(h,kprime,k,s,J,p_gg,zlowerbar,tauE) (s>J)*(1-p_gg)*tauE*max(kprime-zlowerbar,0); % If you are retired: the probability of dying times the estate tax you would pay

% Now define the functions for the General Equilibrium conditions
%     Should be written so that closer the value given by the function is to zero, the closer the general eqm condition is to being met.
% The requirement that the interest rate equals the marginal product of capital
GeneralEqmEqns.CapitalMarket = @(r,K,L,theta,delta) r-(theta*(K^(theta-1))*(L^(1-theta))-delta); 
% Government budget balance
GeneralEqmEqns.GovBudget = @(G,Pensions,IncomeTaxRevenue,EstateTaxRevenue) G+Pensions-IncomeTaxRevenue-EstateTaxRevenue; % The roles of 'a3' is captured in the total revenue of income taxes

if doPart(1)==1 % doPart(1): the replication (stationary general eqm, Tables 3-9)

%% Test a few commands out before getting into the main part of General equilibrium
Params.r=0.045;
tic;
[V, Policy]=ValueFnIter_InfHorz(n_d, n_a, n_z, d_grid, a_grid, z_grid, pi_z, ReturnFn, Params, DiscountFactorParamNames, [], vfoptions);
vftime=toc
tic;
StationaryDist=StationaryDist_InfHorz(Policy,n_d,n_a,n_z,pi_z,simoptions,Params);
statdisttime=toc
tic;
AggVars=EvalFnOnAgentDist_AggVars_InfHorz(StationaryDist, Policy, FnsToEvaluate, Params, [], n_d, n_a, n_z, d_grid, a_grid, z_grid, simoptions);
aggvarstime=toc

%% Solve the baseline model

if SkipGE==0
    % Find the competitive equilibrium
    % heteroagentoptions.pgrid=p_grid;
    Params.r=0.045;
    heteroagentoptions.verbose=1;
    [p_eqm,GECondns]=HeteroAgentStationaryEqm_InfHorz(n_d, n_a, n_z, 0, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, [], [], [], GEPriceParamNames,heteroagentoptions, simoptions, vfoptions);
    
    % Evaluate a few objects at the equilibrium
    Params.r=p_eqm.r;
    Params.G=p_eqm.G;
    Params.w=(1-Params.theta)*(((Params.r+Params.delta)/(Params.theta))^(Params.theta/(Params.theta-1)));
        
    [V, Policy]=ValueFnIter_InfHorz(n_d, n_a, n_z, d_grid, a_grid, z_grid, pi_z, ReturnFn, Params, DiscountFactorParamNames, [], vfoptions);
    
    StationaryDist=StationaryDist_InfHorz(Policy,n_d,n_a,n_z,pi_z,simoptions, Params);
    % Check the mass near the top of the wealth grid
    massbyk=gather(sum(reshape(StationaryDist,[n_a,n_z]),2));
    fprintf('Benchmark: largest wealth grid point with mass above 1e-9 is %8.2f (grid max %8.2f); mass on the top 10 grid points is %8.2e \n',a_grid(find(massbyk>1e-9,1,'last')),a_grid(end),sum(massbyk(end-9:end)))

    save ./SavedOutput/CastanedaDiazGimenezRiosRull2003.mat p_eqm Params GECondns a_grid V Policy StationaryDist

else
    load ./SavedOutput/CastanedaDiazGimenezRiosRull2003.mat p_eqm Params GECondns a_grid V Policy StationaryDist
end


%% Reproduce Tables

% pi_z is Gamma
Gamma=pi_z; % Just allows me to write code that is more obviously in line with notation of paper

% Tables 3, 4, & 5 simply report the calibrated parameters. 
% While not really part of replication I reproduce these anyway (combining Tables 4 & 5 into a single table)
CastanedaDiazGimenezRiosRull2003_Tables345

% First, calculate all of model statistics that appear in Table 6
FnsToEvaluate=struct(); % clear out what was previously
FnsToEvaluate.K = @(h,kprime,k,s) k; %K
FnsToEvaluate.I = @(h,kprime,k,s,delta) kprime-k*(1-delta); % I
FnsToEvaluate.L = @(h,kprime,k,s,e1,e2,e3,e4) h*(e1*(s==1)+e2*(s==2)+e3*(s==3)+e4*(s==4)); % Efficiency hours worked: L
FnsToEvaluate.H = @(h,kprime,k,s) h; % H
FnsToEvaluate.IncomeTaxRevenue = @(h,kprime,k,s,J,r,theta,delta,omega,e1,e2,e3,e4,a0,a1,a2,a3) CDGRR2003_IncomeTaxRevenueFn(h,kprime,k,s,J,r,theta,delta,omega,e1,e2,e3,e4,a0,a1,a2,a3);
FnsToEvaluate.Pensions = @(h,kprime,k,s,J,omega) omega*(s>J); % If you are retired you earn pension omega (otherwise it is zero).
FnsToEvaluate.EstateTaxRevenue  = @(h,kprime,k,s,J,p_gg,zlowerbar,tauE) (s>J)*(1-p_gg)*tauE*max(kprime-zlowerbar,0); % If you are retired: the probability of dying times the estate tax you would pay
FnsToEvaluate.Consumption = @(h,kprime,k,s,J,r,theta,delta,omega,e1,e2,e3,e4,a0,a1,a2,a3) CDGRR2003_ConsumptionFn(h,kprime,k,s,J,r,theta,delta,omega,e1,e2,e3,e4,a0,a1,a2,a3);
AllStats=EvalFnOnAgentDist_AllStats_InfHorz(StationaryDist, Policy, FnsToEvaluate, Params, [], n_d, n_a, n_z, d_grid, a_grid, z_grid, simoptions);


Y=(AllStats.K.Mean^Params.theta)*(AllStats.L.Mean^(1-Params.theta));

Benchmark_KY=gather([AllStats.K.Mean, Y]); % kept for doPart(2), which reports the change in K and Y from abolishing estate taxation

Table6variables(1)=AllStats.K.Mean/Y; % K/Y
Table6variables(2)=100*AllStats.I.Mean/Y; % I/Y as %age
Table6variables(3)=100*(AllStats.IncomeTaxRevenue.Mean+AllStats.EstateTaxRevenue.Mean-AllStats.Pensions.Mean)/Y; % G/Y  as %age: G=T-Tr=(Income Tax Revenue+ Estate Tax Revenue) - Pensions
Table6variables(4)=100*AllStats.Pensions.Mean/Y; % Tr/Y  as %age
Table6variables(5)=100*AllStats.EstateTaxRevenue.Mean/Y; % T_E/Y  as %age
Table6variables(6)=100*AllStats.H.Mean/Params.elle; % h  as %age

Table6variables(7)=gather((AllStats.Consumption.StdDeviation/AllStats.Consumption.Mean)/(AllStats.H.StdDeviation/AllStats.H.Mean)); % Coefficient of Variation=std deviation divided by mean. 

Params.w=(1-Params.theta)*(((Params.r+Params.delta)/(Params.theta))^(Params.theta/(Params.theta-1)));

NSimulations=1e6;
e=[Params.e1,Params.e2,Params.e3,Params.e4,0,0,0,0];

% Ratio of earnings of 40 year olds to 20 year olds. This is quite complicated to calculate and so required a dedicated script.
tic;
Table6variables(8)=CDGRR2003_RatioEarningsOldYoung(NSimulations, StationaryDist, Policy, Params, simoptions, n_d,n_a,n_z, d_grid,a_grid,z_grid, Gamma);
ratiotime=toc

% Intergenerational correlation coefficient. This is quite complicated to calculate and so required a dedicated script.
tic;
Table6variables(9)=CDGRR2003_IntergenerationalEarnings(NSimulations,StationaryDist, Policy, Params, simoptions, n_d,n_a,n_z,d_grid,a_grid,z_grid, Gamma);
intergentime=toc

%Table 6
FID = fopen('./SavedOutput/LatexInputs/CastanedaDiazGimenezRiosRull2003_Table6.tex', 'w');
fprintf(FID, 'Values of the Targeted Ratios and Aggregates in the United States and in the Benchmark Model Economies \\\\ \n');
fprintf(FID, '\\begin{tabular*}{1.00\\textwidth}{@{\\extracolsep{\\fill}}lccccccccc} \n \\hline \\hline \n');
fprintf(FID, ' & $K/Y$ & $I/Y$ & $G/Y$ & $Tr/Y$ & $T_E/Y$ & $mean(h)$ & $CV_C/CV_H$ & $e_{40/20}$ & $\\rho(f,s)$ \\\\ \n \\hline \n');
fprintf(FID, ' Benchmark              & %8.2f & %8.1f\\%% & %8.1f\\%% & %8.1f\\%% & %8.2f\\%% & %8.1f\\%% & %8.2f & %8.2f & %8.2f \\\\ \n', Table6variables);
fprintf(FID, '\\hline \\hline \n \\end{tabular*} \n');
fprintf(FID, '\\begin{minipage}[t]{1.00\\textwidth}{\\baselineskip=.5\\baselineskip \\vspace{.3cm} \\footnotesize{ \n');
fprintf(FID, 'Note: Variable $mean(h)$ (column 6) denotes the average share of disposable time allocated to the market. The statistic $CV_c/CV_h$ (column 7) is the ratio of the coefficients of variation of consumption and of hours worked. \\\\ \n');
fprintf(FID, '$e_{40/20}$ is the ratio of the average earnings of households aged 46--50 to those aged 26--30, among households that work throughout. $\\rho(f,s)$ is the intergenerational correlation between the average lifetime earnings of a household and of its descendant. Both are computed by simulation.');
fprintf(FID, '}} \\end{minipage}');
fclose(FID);


% Calculate Distributions of Earnings and Wealth for Table 7
Table7variables=nan(2,9);
%  Gini for Earnings
Table7variables(1,1)=AllStats.L.Gini;
%  Earnings Lorenz Curve: Quintiles (%) 
Table7variables(1,2:6)=100*(AllStats.L.LorenzCurve([20,40,60,80,100])-[0;AllStats.L.LorenzCurve([20,40,60,80])]);
%  Earnings Lorenz Curve: 90-95, 95-99, and 99-100 (%)
Table7variables(1,7:9)=100*(AllStats.L.LorenzCurve([95,99,100])-AllStats.L.LorenzCurve([90,95,99]));
%  Gini for Wealth
Table7variables(2,1)=AllStats.K.Gini;
%  Wealth Lorenz Curve: Quintiles (%)
Table7variables(2,2:6)=100*(AllStats.K.LorenzCurve([20,40,60,80,100])-[0;AllStats.K.LorenzCurve([20,40,60,80])]);
%  Wealth Lorenz Curve: 90-95, 95-99, and 99-100 (%)
Table7variables(2,7:9)=100*(AllStats.K.LorenzCurve([95,99,100])-AllStats.K.LorenzCurve([90,95,99]));

% Table 7
FID = fopen('./SavedOutput/LatexInputs/CastanedaDiazGimenezRiosRull2003_Table7.tex', 'w');
fprintf(FID, 'Distributions of Earnings and of Wealth in the United States and in the Benchmark Model Economies (\\%%) \\\\ \n');
fprintf(FID, '\\begin{tabular*}{1.00\\textwidth}{@{\\extracolsep{\\fill}}lccccccccc} \n \\hline \\hline \n');
fprintf(FID, '& & & & & & & \\multicolumn{3}{c}{(TOP GROUPS} \\\\ \n');
fprintf(FID, '& & \\multicolumn{5}{c}{QUINTILE} & \\multicolumn{3}{c}{(Percentile)} \\\\ \\cline{3-7} \\cline{8-10} \n');
fprintf(FID, 'ECONOMY        & GINI  & First  & Second & Third & Fourth & Fifth & 90th-95th & 95th-99th & 99th-100th \\\\ \n \\hline \n');
fprintf(FID, '& \\multicolumn{9}{c}{A. Distribution of Earnings} \\\\ \n \\cline{2-10} \n');
fprintf(FID, ' Benchmark     & %8.2f & %8.2f  & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f \\\\ \n \\cline{2-10} \n', Table7variables(1,:));
fprintf(FID, '& \\multicolumn{9}{c}{B. Distribution of Wealth} \\\\ \n \\cline{2-10} \n');
fprintf(FID, ' Benchmark     & %8.2f & %8.2f  & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f \\\\ \n', Table7variables(2,:));
fprintf(FID, '\\hline \n \\end{tabular*} \n');
% fprintf(FID, '\\begin{minipage}[t]{1.00\\textwidth}{\\baselineskip=.5\\baselineskip \\vspace{.3cm} \\footnotesize{ \n');
% fprintf(FID, 'Note:  \\\\ \n');
% fprintf(FID, '}} \\end{minipage}');
fclose(FID);

% Calculate Distributions of Consumption for Table 8
Table8variables=nan(2,9);
% Calculate cutoff for wealthiest 1%
temp=cumsum(sum(StationaryDist,2)); % cdf on wealth dimension alone
[thisshouldequal99,cutoff_wealth1percent_index]=max(temp>0.99); % index
cutoff_wealth1percent=k_grid(cutoff_wealth1percent_index); % value
Params.cutoff_wealth1percent=cutoff_wealth1percent;
% We can set up a conditional restriction based on being below this cutoff,
% which is effectively going to exclude the top 1 percent
simoptions2=simoptions;
simoptions2.conditionalrestrictions.ExWealthiest1percent=@(h,kprime,k,s,cutoff_wealth1percent) (k<cutoff_wealth1percent);
% We only want consumption for the ExWealthiest1percent
FnsToEvaluate2.Consumption=FnsToEvaluate.Consumption;
AllStats=EvalFnOnAgentDist_AllStats_InfHorz(StationaryDist, Policy, FnsToEvaluate2, Params, [], n_d, n_a, n_z, d_grid, a_grid, z_grid, simoptions2);
%  Gini for Consumption_ExWealthiest1percent
Table8variables(1,1)=AllStats.ExWealthiest1percent.Consumption.Gini;
%  Consumption_ExWealthiest1percent Lorenz Curve: Quintiles (%) 
Table8variables(1,2:6)=100*(AllStats.ExWealthiest1percent.Consumption.LorenzCurve([20,40,60,80,100])-[0;AllStats.ExWealthiest1percent.Consumption.LorenzCurve([20,40,60,80])]);
%  Consumption_ExWealthiest1percent Lorenz Curve: 90-95, 95-99, and 99-100 (%)
Table8variables(1,7:9)=100*(AllStats.ExWealthiest1percent.Consumption.LorenzCurve([95,99,100])-AllStats.ExWealthiest1percent.Consumption.LorenzCurve([90,95,99]));
%  Gini for Consumption
Table8variables(2,1)=AllStats.Consumption.Gini;
%  Consumption Lorenz Curve: Quintiles (%) 
Table8variables(2,2:6)=100*(AllStats.Consumption.LorenzCurve([20,40,60,80,100])-[0;AllStats.Consumption.LorenzCurve([20,40,60,80])]);
%  Consumption Lorenz Curve: 90-95, 95-99, and 99-100 (%)
Table8variables(2,7:9)=100*(AllStats.Consumption.LorenzCurve([95,99,100])-AllStats.Consumption.LorenzCurve([90,95,99]));


% Table 8
FID = fopen('./SavedOutput/LatexInputs/CastanedaDiazGimenezRiosRull2003_Table8.tex', 'w');
fprintf(FID, 'Distribution of Consumption in the United States and in the Benchmark Model Economies (\\%%) \\\\ \n');
fprintf(FID, '\\begin{tabular*}{1.00\\textwidth}{@{\\extracolsep{\\fill}}lccccccccc} \n \\hline \\hline \n');
fprintf(FID, '& & & & & & & \\multicolumn{3}{c}{(TOP GROUPS} \\\\ \n');
fprintf(FID, '& & \\multicolumn{5}{c}{QUINTILE} & \\multicolumn{3}{c}{(Percentile)} \\\\ \\cline{3-7} \\cline{8-10} \n');
fprintf(FID, 'ECONOMY        & GINI  & First  & Second & Third & Fourth & Fifth & 90th-95th & 95th-99th & 99th-100th \\\\ \n \\hline \n');
fprintf(FID, '\\multicolumn{10}{l}{Benchmark:} \\\\ \n');
fprintf(FID, '\\multicolumn{10}{l}{\\quad Wealthiest} \\\\ \n');
fprintf(FID, '\\quad 1\\%% Excluded & %8.2f & %8.2f  & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f \\\\ \n', Table8variables(1,:));
fprintf(FID, '\\quad Entire Sample & %8.2f & %8.2f  & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f \\\\ \n', Table8variables(2,:));
fprintf(FID, '\\hline \n \\end{tabular*} \n');
fclose(FID);


% Transition Probabilities needed for Table 9
FnsToEvaluate3.L=FnsToEvaluate.L;
FnsToEvaluate3.K=FnsToEvaluate.K;

simoptions.transprobs={'L','K'};
simoptions.timehorizons=5; % 5 period transitions
simoptions.transprobquantiles=5; % number of quantiles to use when calculating transition probabilities
CorrTransProbs=EvalFnOnAgentDist_AutoCorrTransProbs_InfHorz(StationaryDist,Policy,FnsToEvaluate3,Params,[],n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,simoptions);

Table9variables=zeros(2,5,'gpuArray');
for ii=1:5
    Table9variables(1,ii)=CorrTransProbs.L.tperiods5.TransitionProbs(ii,ii); % Probability of staying in same quintile, hence ii-ii entry.
    Table9variables(2,ii)=CorrTransProbs.K.tperiods5.TransitionProbs(ii,ii);
end
% Note: the third quintile of earnings is not well defined because so many
% agents are in first s state and choose same labor supply that it cannot
% be distinguished from the second quintile.

%Table 9
FID = fopen('./SavedOutput/LatexInputs/CastanedaDiazGimenezRiosRull2003_Table9.tex', 'w');
fprintf(FID, 'Earnings and Wealth Persistence in the United States and in the Benchmark Model Economies: Fraction of Households That Remain In The Same Quintile After Five Years \\\\ \n');
fprintf(FID, '\\begin{tabular*}{1.00\\textwidth}{@{\\extracolsep{\\fill}}lccccc} \n \\hline \\hline \n');
fprintf(FID, ' & \\multicolumn{5}{c}{QUINTILE} \\\\ \n');
fprintf(FID, 'ECONOMY & First  & Second & Third & Fourth & Fifth \\\\ \n \\hline \n');
fprintf(FID, '& \\multicolumn{5}{c}{A. Earnings Persistence} \\\\ \n \\cline{2-6} \n');
fprintf(FID, 'Benchmark      & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f \\\\ \n', Table9variables(1,:));
fprintf(FID, '& \\multicolumn{5}{c}{B. Wealth Persistence} \\\\ \n \\cline{2-6} \n');
fprintf(FID, 'Benchmark      & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f \\\\ \n', Table9variables(2,:));
fprintf(FID, '\\hline \n \\end{tabular*} \n');
fprintf(FID, '\\begin{minipage}[t]{1.00\\textwidth}{\\baselineskip=.5\\baselineskip \\vspace{.3cm} \\footnotesize{ \n');
fprintf(FID, 'Note: Computed from the stationary agent distribution. \\\\ \n');
fprintf(FID, '}} \\end{minipage}');
fclose(FID);

% Keep the benchmark statistics, Tables 13-15 (doPart(2)) report them alongside the economy without estate taxes
Table6variables=gather(Table6variables); Table7variables=gather(Table7variables); Table9variables=gather(Table9variables);
save ./SavedOutput/CDGRR2003_BenchmarkTables.mat Table6variables Table7variables Table9variables Benchmark_KY

%% Take a look at a few things

% % Take a look at the policy functions
% plot(l_grid(shiftdim(Policy(1,:,1:4),1)))
% plot(a_grid(shiftdim(Policy(2,:,1:4),1)))
%
% % Where is everyone on the asset distribution (making sure no-one hits the top)
% plot(cumsum(sum(StationaryDist,2)))



















end % end of doPart(1)


if doPart(2)==1 % doPart(2): no estate tax (Section VI), Tables 13-15
%% A Policy Experiment: Abolishing Estate Taxation
% Same fundamentals as the benchmark, including the values of government expenditures G and of transfers (omega), and the
% progressive part of the income tax function (a0,a1,a2). Estates are not taxed (tauE=0), and the proportional part of the
% income tax function, a3, adjusts so that the government budget balances. So the general eqm is on r and a3, with G at its benchmark value.
load ./SavedOutput/CastanedaDiazGimenezRiosRull2003.mat Params % the benchmark, including the general eqm G
load ./SavedOutput/CDGRR2003_BenchmarkTables.mat Table6variables Table7variables Table9variables % the benchmark statistics
Benchmark_Table6variables=Table6variables;
Benchmark_Table7variables=Table7variables;
Benchmark_Table9variables=Table9variables;

Params.tauE=0; % no estate tax

GEPriceParamNames_NoET={'r','a3'};

FnsToEvaluate=struct(); % clear out what was previously
FnsToEvaluate.K = @(h,kprime,k,s) k; % K
FnsToEvaluate.L = @(h,kprime,k,s,e1,e2,e3,e4) h*(e1*(s==1)+e2*(s==2)+e3*(s==3)+e4*(s==4)); % Efficiency hours worked: L
FnsToEvaluate.IncomeTaxRevenue = @(h,kprime,k,s,J,r,theta,delta,omega,e1,e2,e3,e4,a0,a1,a2,a3) CDGRR2003_IncomeTaxRevenueFn(h,kprime,k,s,J,r,theta,delta,omega,e1,e2,e3,e4,a0,a1,a2,a3);
FnsToEvaluate.Pensions = @(h,kprime,k,s,J,omega) omega*(s>J); % If you are retired you earn pension omega (otherwise it is zero).
FnsToEvaluate.EstateTaxRevenue  = @(h,kprime,k,s,J,p_gg,zlowerbar,tauE) (s>J)*(1-p_gg)*tauE*max(kprime-zlowerbar,0); % (is zero, as tauE=0)

heteroagentoptions.verbose=1;
[p_eqm_NoET,GECondns_NoET]=HeteroAgentStationaryEqm_InfHorz(n_d, n_a, n_z, 0, pi_z, d_grid, a_grid, z_grid, ReturnFn, FnsToEvaluate, GeneralEqmEqns, Params, DiscountFactorParamNames, [], [], [], GEPriceParamNames_NoET,heteroagentoptions, simoptions, vfoptions);

Params.r=p_eqm_NoET.r;
Params.a3=p_eqm_NoET.a3;
Params.w=(1-Params.theta)*(((Params.r+Params.delta)/(Params.theta))^(Params.theta/(Params.theta-1)));

[V, Policy]=ValueFnIter_InfHorz(n_d, n_a, n_z, d_grid, a_grid, z_grid, pi_z, ReturnFn, Params, DiscountFactorParamNames, [], vfoptions);
StationaryDist=StationaryDist_InfHorz(Policy,n_d,n_a,n_z,pi_z,simoptions, Params);
% Check the mass near the top of the wealth grid
massbyk=gather(sum(reshape(StationaryDist,[n_a,n_z]),2));
fprintf('No estate tax: largest wealth grid point with mass above 1e-9 is %8.2f (grid max %8.2f); mass on the top 10 grid points is %8.2e \n',a_grid(find(massbyk>1e-9,1,'last')),a_grid(end),sum(massbyk(end-9:end)))

save ./SavedOutput/CastanedaDiazGimenezRiosRull2003_NoEstateTax.mat p_eqm_NoET Params GECondns_NoET a_grid V Policy StationaryDist

fprintf('No estate tax: general eqm r=%8.4f, a3=%8.4f (benchmark a3=0.144) \n', Params.r, Params.a3)

% Statistics of Table 13 (same as Table 6)
FnsToEvaluate=struct(); % clear out what was previously
FnsToEvaluate.K = @(h,kprime,k,s) k; %K
FnsToEvaluate.I = @(h,kprime,k,s,delta) kprime-k*(1-delta); % I
FnsToEvaluate.L = @(h,kprime,k,s,e1,e2,e3,e4) h*(e1*(s==1)+e2*(s==2)+e3*(s==3)+e4*(s==4)); % Efficiency hours worked: L
FnsToEvaluate.H = @(h,kprime,k,s) h; % H
FnsToEvaluate.IncomeTaxRevenue = @(h,kprime,k,s,J,r,theta,delta,omega,e1,e2,e3,e4,a0,a1,a2,a3) CDGRR2003_IncomeTaxRevenueFn(h,kprime,k,s,J,r,theta,delta,omega,e1,e2,e3,e4,a0,a1,a2,a3);
FnsToEvaluate.Pensions = @(h,kprime,k,s,J,omega) omega*(s>J); % If you are retired you earn pension omega (otherwise it is zero).
FnsToEvaluate.EstateTaxRevenue  = @(h,kprime,k,s,J,p_gg,zlowerbar,tauE) (s>J)*(1-p_gg)*tauE*max(kprime-zlowerbar,0); % (is zero, as tauE=0)
FnsToEvaluate.Consumption = @(h,kprime,k,s,J,r,theta,delta,omega,e1,e2,e3,e4,a0,a1,a2,a3) CDGRR2003_ConsumptionFn(h,kprime,k,s,J,r,theta,delta,omega,e1,e2,e3,e4,a0,a1,a2,a3);
AllStats=EvalFnOnAgentDist_AllStats_InfHorz(StationaryDist, Policy, FnsToEvaluate, Params, [], n_d, n_a, n_z, d_grid, a_grid, z_grid, simoptions);

Y=(AllStats.K.Mean^Params.theta)*(AllStats.L.Mean^(1-Params.theta));

Table13variables=zeros(1,9);
Table13variables(1)=AllStats.K.Mean/Y; % K/Y
Table13variables(2)=100*AllStats.I.Mean/Y; % I/Y as %age
Table13variables(3)=100*(AllStats.IncomeTaxRevenue.Mean+AllStats.EstateTaxRevenue.Mean-AllStats.Pensions.Mean)/Y; % G/Y  as %age
Table13variables(4)=100*AllStats.Pensions.Mean/Y; % Tr/Y  as %age
Table13variables(5)=100*AllStats.EstateTaxRevenue.Mean/Y; % T_E/Y  as %age
Table13variables(6)=100*AllStats.H.Mean/Params.elle; % h  as %age
Table13variables(7)=gather((AllStats.Consumption.StdDeviation/AllStats.Consumption.Mean)/(AllStats.H.StdDeviation/AllStats.H.Mean)); % ratio of coefficients of variation

NSimulations=1e6;
Gamma=pi_z;
% Ratio of earnings of 40 year olds to 20 year olds (simulated, as for Table 6)
tic;
Table13variables(8)=CDGRR2003_RatioEarningsOldYoung(NSimulations, StationaryDist, Policy, Params, simoptions, n_d,n_a,n_z, d_grid,a_grid,z_grid, Gamma);
ratiotime_NoET=toc
% Intergenerational correlation coefficient (simulated, as for Table 6)
tic;
Table13variables(9)=CDGRR2003_IntergenerationalEarnings(NSimulations,StationaryDist, Policy, Params, simoptions, n_d,n_a,n_z,d_grid,a_grid,z_grid, Gamma);
intergentime_NoET=toc

% Change in output and capital from abolishing estate taxation (the paper, Section VI, reports +0.35% for output and +0.87% for capital)
load ./SavedOutput/CDGRR2003_BenchmarkTables.mat Benchmark_KY
fprintf('No estate tax: change in output %8.2f percent, change in capital %8.2f percent (relative to benchmark) \n', 100*(Y/Benchmark_KY(2)-1), 100*(gather(AllStats.K.Mean)/Benchmark_KY(1)-1))

% Statistics of Table 14 (same as Table 7)
Table14variables=nan(2,9);
Table14variables(1,1)=AllStats.L.Gini;
Table14variables(1,2:6)=100*(AllStats.L.LorenzCurve([20,40,60,80,100])-[0;AllStats.L.LorenzCurve([20,40,60,80])]);
Table14variables(1,7:9)=100*(AllStats.L.LorenzCurve([95,99,100])-AllStats.L.LorenzCurve([90,95,99]));
Table14variables(2,1)=AllStats.K.Gini;
Table14variables(2,2:6)=100*(AllStats.K.LorenzCurve([20,40,60,80,100])-[0;AllStats.K.LorenzCurve([20,40,60,80])]);
Table14variables(2,7:9)=100*(AllStats.K.LorenzCurve([95,99,100])-AllStats.K.LorenzCurve([90,95,99]));
Table14variables=gather(Table14variables);

% Statistics of Table 15 (same as Table 9)
FnsToEvaluate3=struct();
FnsToEvaluate3.L=FnsToEvaluate.L;
FnsToEvaluate3.K=FnsToEvaluate.K;
simoptions.transprobs={'L','K'};
simoptions.timehorizons=5; % 5 period transitions
simoptions.transprobquantiles=5; % number of quantiles to use when calculating transition probabilities
CorrTransProbs=EvalFnOnAgentDist_AutoCorrTransProbs_InfHorz(StationaryDist,Policy,FnsToEvaluate3,Params,[],n_d,n_a,n_z,d_grid,a_grid,z_grid,pi_z,simoptions);
Table15variables=zeros(2,5);
for ii=1:5
    Table15variables(1,ii)=gather(CorrTransProbs.L.tperiods5.TransitionProbs(ii,ii)); % Probability of staying in same quintile, hence ii-ii entry.
    Table15variables(2,ii)=gather(CorrTransProbs.K.tperiods5.TransitionProbs(ii,ii));
end

save ./SavedOutput/CDGRR2003_NoEstateTaxTables.mat Table13variables Table14variables Table15variables

%Table 13
FID = fopen('./SavedOutput/LatexInputs/CastanedaDiazGimenezRiosRull2003_Table13.tex', 'w');
fprintf(FID, 'Targeted Macroeconomic Ratios and Aggregates in the Model Economies \\\\ \n');
fprintf(FID, '\\begin{tabular*}{1.00\\textwidth}{@{\\extracolsep{\\fill}}lccccccccc} \n \\hline \\hline \n');
fprintf(FID, ' & $K/Y$ & $I/Y$ & $G/Y$ & $Tr/Y$ & $T_E/Y$ & $mean(h)$ & $CV_C/CV_H$ & $e_{40/20}$ & $\\rho(f,s)$ \\\\ \n \\hline \n');
fprintf(FID, ' Benchmark      & %8.2f & %8.1f\\%% & %8.1f\\%% & %8.1f\\%% & %8.2f\\%% & %8.1f\\%% & %8.2f & %8.2f & %8.2f \\\\ \n', Benchmark_Table6variables);
fprintf(FID, ' No estate tax  & %8.2f & %8.1f\\%% & %8.1f\\%% & %8.1f\\%% & %8.2f\\%% & %8.1f\\%% & %8.2f & %8.2f & %8.2f \\\\ \n', Table13variables);
fprintf(FID, '\\hline \\hline \n \\end{tabular*} \n');
fprintf(FID, '\\begin{minipage}[t]{1.00\\textwidth}{\\baselineskip=.5\\baselineskip \\vspace{.3cm} \\footnotesize{ \n');
fprintf(FID, 'Note: See note to Table 6. \n');
fprintf(FID, '}} \\end{minipage}');
fclose(FID);

% Table 14
FID = fopen('./SavedOutput/LatexInputs/CastanedaDiazGimenezRiosRull2003_Table14.tex', 'w');
fprintf(FID, 'Distributions of Earnings and Wealth in the Model Economies (\\%%) \\\\ \n');
fprintf(FID, '\\begin{tabular*}{1.00\\textwidth}{@{\\extracolsep{\\fill}}lccccccccc} \n \\hline \\hline \n');
fprintf(FID, '& & & & & & & \\multicolumn{3}{c}{(TOP GROUPS} \\\\ \n');
fprintf(FID, '& & \\multicolumn{5}{c}{QUINTILE} & \\multicolumn{3}{c}{(Percentile)} \\\\ \\cline{3-7} \\cline{8-10} \n');
fprintf(FID, 'ECONOMY        & GINI  & First  & Second & Third & Fourth & Fifth & 90th-95th & 95th-99th & 99th-100th \\\\ \n \\hline \n');
fprintf(FID, '& \\multicolumn{9}{c}{A. Distribution of Earnings} \\\\ \n \\cline{2-10} \n');
fprintf(FID, ' Benchmark     & %8.2f & %8.2f  & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f \\\\ \n', Benchmark_Table7variables(1,:));
fprintf(FID, ' No estate tax & %8.2f & %8.2f  & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f \\\\ \n \\cline{2-10} \n', Table14variables(1,:));
fprintf(FID, '& \\multicolumn{9}{c}{B. Distribution of Wealth} \\\\ \n \\cline{2-10} \n');
fprintf(FID, ' Benchmark     & %8.2f & %8.2f  & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f \\\\ \n', Benchmark_Table7variables(2,:));
fprintf(FID, ' No estate tax & %8.2f & %8.2f  & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f \\\\ \n', Table14variables(2,:));
fprintf(FID, '\\hline \n \\end{tabular*} \n');
fclose(FID);

%Table 15
FID = fopen('./SavedOutput/LatexInputs/CastanedaDiazGimenezRiosRull2003_Table15.tex', 'w');
fprintf(FID, 'Earnings and Wealth Persistence in the Model Economies: Fractions of Households That Remain in the Same Quintile after Five Years \\\\ \n');
fprintf(FID, '\\begin{tabular*}{1.00\\textwidth}{@{\\extracolsep{\\fill}}lccccc} \n \\hline \\hline \n');
fprintf(FID, ' & \\multicolumn{5}{c}{QUINTILE} \\\\ \n');
fprintf(FID, 'ECONOMY & First  & Second & Third & Fourth & Fifth \\\\ \n \\hline \n');
fprintf(FID, '& \\multicolumn{5}{c}{A. Earnings Persistence} \\\\ \n \\cline{2-6} \n');
fprintf(FID, 'Benchmark      & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f \\\\ \n', Benchmark_Table9variables(1,:));
fprintf(FID, 'No estate tax  & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f \\\\ \n', Table15variables(1,:));
fprintf(FID, '& \\multicolumn{5}{c}{B. Wealth Persistence} \\\\ \n \\cline{2-6} \n');
fprintf(FID, 'Benchmark      & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f \\\\ \n', Benchmark_Table9variables(2,:));
fprintf(FID, 'No estate tax  & %8.2f & %8.2f & %8.2f & %8.2f & %8.2f \\\\ \n', Table15variables(2,:));
fprintf(FID, '\\hline \n \\end{tabular*} \n');
fclose(FID);

end % end of doPart(2)

%% End of run
fprintf('CastanedaDiazGimenezRiosRull2003: run finished (doPart=%s)\n',mat2str(doPart))
diary off
