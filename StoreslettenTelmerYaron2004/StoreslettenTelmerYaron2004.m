% Replication of Storesletten, Telmer & Yaron (2004) - Consumption and Risk Sharing over the Life Cycle
% Journal of Monetary Economics 51, 609-633.
%
% Life-cycle (OLG) general equilibrium model with uninsurable earnings risk.
% No decision variable (inelastic labor), except a dummy one in the social security economy.
% Endogenous states: assets (a); and in the social security economy also average lifetime labor
%   endowment (nbar), as an experienceassetze.
% Exogenous states: persistent shock z (unit root in the benchmark), fixed effect alpha (as a second z
%   with an identity transition), transitory shock e (iid, as an e variable).
% Age: 22 to 99 (dead by 100), retire at 65.
%
% The paper has no tables; its results are Figures 1-6. Figures 1-2 are data only (PSID earnings, CEX
% consumption), Figure 3 is the earnings-variance fit, Figures 4-6 are model results. The welfare numbers
% of Section 5 (c_l=27.4%, c_a=20.2%, Var(V_a)/Var(w)=0.47), the 20% shock reduction of Section 4 and the
% robustness exercises of Sections 4.4.2-4.4.5 are reported only in the text and are not replicated.
%
% Where the paper is silent or contradicts itself, see the comments at each place, and the LaTeX write-up
% (LatexDoc/). Main ones:
%   - eqn (14), the pension formula, is read with marginal rates 0.9/0.32/0.15 (as printed it is discontinuous)
%   - the pension budget constraint, printed W*int(B)=W*N*(1-tau), is tau*W*N = W*int(B)
%   - the retiree budget (12) is printed without the (1+g) on aprime; detrending puts it there for everyone
%   - the unit-root shock is discretized with Fella-Gallipoli-Pan (extended Rouwenhorst), 21 points
%     (STY2004: 62 points, Tauchen-Hussey)
%   - beta is calibrated, as in STY2004: in the benchmark so that K/Y=2.7 (which with delta=0.109 gives
%     R=1.04, STY2004 footnote 6), in the low-wealth economy so that wealth is halved (STY2004: wealth/income
%     3.1 to 1.5) at benchmark prices; STY2004's own values (0.962, 0.933) belong to their model
%   - social security economy and Figure 6 re-solve general equilibrium in r with the benchmark beta

%% Run infrastructure (diary, paths, output folders)
savename='STY2004';

diary off
if exist(['./',savename,'_Diary.txt'],'file'), delete(['./',savename,'_Diary.txt']); end
diary(['./',savename,'_Diary.txt'])

addpath('./STY2004subcodes');
% To run on server, we need to tell Matlab where to find VFI Toolkit
if exist('./VFIToolkit-matlab','dir'); addpath(genpath('./VFIToolkit-matlab/')); end

if ~exist('SavedOutput','dir'); mkdir('SavedOutput'); end
if ~exist('./SavedOutput/Graphs','dir'); mkdir('./SavedOutput/Graphs'); end
if ~exist('./SavedOutput/LatexInputs','dir'); mkdir('./SavedOutput/LatexInputs'); end

Params.headlessFigures=1; % set to 1 to render figures offscreen (needed for headless MATLAB, e.g. the server); PNGs still saved
if Params.headlessFigures==1
    set(0,'DefaultFigureVisible','off');
end

doPart=[1,1,1,1];
doDataPart=[0,0]; % doPart(1): [CEX, PSID]; each saves its own .mat, figures need both
% Both run locally 2026-11-30 (CPU, a few minutes each): SavedOutput/STY2004_Data_CEX.mat (reads the shared archive
% ../../DataSets/CEX, which the server copy does not have) and SavedOutput/STY2004_Data_PSID.mat (extract J367826 in
% ./Data/PSID/). doPart(1) with doDataPart=[0,0] just redraws Figures 1-3 from the saved data.
% doPart(1): data work: CEX consumption (-> SavedOutput/STY2004_Data_CEX.mat), PSID earnings
%            (-> SavedOutput/STY2004_Data_PSID.mat), Figures 1, 2, 3
% doPart(2): benchmark economy (no social security), general eqm, Figure 4   -> SavedOutput/STY2004_Benchmark.mat
% doPart(3): low-wealth economy (beta calibrated to halve wealth, benchmark prices) and social security economy (general eqm), Figure 5
%                                                                              -> SavedOutput/STY2004_Fig5.mat
% doPart(4): persistence sweep, general eqm for each rho, Figure 6 (resumable) -> SavedOutput/STY2004_Fig6.mat
% A part that is switched off loads what later parts need from its .mat (only named variables).
% Setup (parameters, grids, functions) always runs, it is cheap; it needs the PSID mean earnings profile
% (kappa_h), so it comes after doPart(1).

%% doPart(1): data work
if doPart(1)==1
    if doDataPart(1)==1
        CEX=STY2004_CEXDataWork('../../DataSets/CEX'); % shared CEX PUMD archive (Matlab_Codes/DataSets/CEX)
        save('./SavedOutput/STY2004_Data_CEX.mat','CEX')
    end
    if doDataPart(2)==1
        % PSID extract: see HandInputs/STY2004_PSIDVariableRequest.txt
        PSID=STY2004_PSIDDataWork('./Data/PSID/J367826','./HandInputs/STY2004_PSIDVariables.csv'); % extract J367826, downloaded 2026-11-29
        save('./SavedOutput/STY2004_Data_PSID.mat','PSID')
    end
end
load('./SavedOutput/STY2004_Data_CEX.mat','CEX')
load('./SavedOutput/STY2004_Data_PSID.mat','PSID')

if doPart(1)==1
    % Figure 1: variance of log earnings and log consumption by age
    fig=figure(1); clf
    hl_(1)=plot(PSID.ages,PSID.varlogearn,'-k','LineWidth',1.5);
    hold on
    hl_(2)=plot(CEX.ages,CEX.varlogc,'--k','LineWidth',1.5);
    xlim([22,75]); ylim([0.1,1]) % STY2004 use 0.2; our PSID earnings dip below 0.2 at the youngest ages
    xlabel('Age'); ylabel('Variance of Log')
    % The key is drawn by hand (a short line and a text label per line, in data coordinates, top left, where
    % the profiles are low): legend() boxes come out narrower than their text on the headless GPU machine
    KeyNames_={'Earnings (PSID)','Consumption (CEX)'};
    xl_=xlim; yl_=ylim;
    for ll_=1:length(hl_)
        yy_=yl_(2)-(yl_(2)-yl_(1))*0.06*ll_;
        line(xl_(1)+(xl_(2)-xl_(1))*[0.03,0.10],[yy_,yy_],'Color',hl_(ll_).Color,'LineStyle',hl_(ll_).LineStyle,'LineWidth',hl_(ll_).LineWidth);
        line(xl_(1)+(xl_(2)-xl_(1))*0.065,yy_,'Color',hl_(ll_).Color,'LineStyle','none','Marker',hl_(ll_).Marker,'MarkerSize',hl_(ll_).MarkerSize);
        text(xl_(1)+(xl_(2)-xl_(1))*0.12,yy_,KeyNames_{ll_},'FontSize',9,'VerticalAlignment','middle');
    end
    hold off
    clear hl_
    saveas(fig,['./SavedOutput/Graphs/',savename,'_Figure1.png'])

    % Figure 2: by education
    fig=figure(2); clf
    tiledlayout(2,1)
    % y-label text is in the titles: in the short tiles the y-label sits on the tick labels on the headless GPU machine
    nexttile
    hl_=plot(PSID.ages,PSID.varlogearn_educ(:,1),'-k',PSID.ages,PSID.varlogearn_educ(:,2),'--k',PSID.ages,PSID.varlogearn_educ(:,3),':k','LineWidth',1.5);
    xlim([22,70]); ylim([0.1,1])
    title('Earnings: variance of log'); xlabel('Age')
    % hand-drawn key, top left (see Figure 1)
    KeyNames_={'No High School','High School','College'};
    xl_=xlim; yl_=ylim;
    for ll_=1:length(hl_)
        yy_=yl_(2)-(yl_(2)-yl_(1))*0.09*ll_;
        line(xl_(1)+(xl_(2)-xl_(1))*[0.03,0.10],[yy_,yy_],'Color',hl_(ll_).Color,'LineStyle',hl_(ll_).LineStyle,'LineWidth',hl_(ll_).LineWidth);
        text(xl_(1)+(xl_(2)-xl_(1))*0.12,yy_,KeyNames_{ll_},'FontSize',9,'VerticalAlignment','middle');
    end
    nexttile
    hl_=plot(CEX.ages,CEX.varlogc_educ(:,1),'-k',CEX.ages,CEX.varlogc_educ(:,2),'--k',CEX.ages,CEX.varlogc_educ(:,3),':k','LineWidth',1.5);
    xlim([20,65]); ylim([0.2,1])
    title('Consumption: variance of log'); xlabel('Age')
    % hand-drawn key, top left (see Figure 1)
    KeyNames_={'No High School','High School','College'};
    xl_=xlim; yl_=ylim;
    for ll_=1:length(hl_)
        yy_=yl_(2)-(yl_(2)-yl_(1))*0.09*ll_;
        line(xl_(1)+(xl_(2)-xl_(1))*[0.03,0.10],[yy_,yy_],'Color',hl_(ll_).Color,'LineStyle',hl_(ll_).LineStyle,'LineWidth',hl_(ll_).LineWidth);
        text(xl_(1)+(xl_(2)-xl_(1))*0.12,yy_,KeyNames_{ll_},'FontSize',9,'VerticalAlignment','middle');
    end
    clear hl_
    saveas(fig,['./SavedOutput/Graphs/',savename,'_Figure2.png'])

    % Figure 3: fit of Var(u_h)=sigma2_alphaeps+sigma2_eta*sum_{j=0}^{h-1} rho^(2j), eqn (3), h=1 at age 22.
    % STY2004 match the intercept, slope and curvature of the profile 'impressionistically'; we fit the three
    % parameters by least squares on ages 23-60 of our data profile, and also plot the formula at STY2004's
    % own values (sigma2_alpha+sigma2_eps=0.2735, sigma2_eta=0.0166, rho=0.9989).
    fitAges=(23:60)';
    vdata=PSID.varlogearn(ismember(PSID.ages,fitAges));
    hfit=fitAges-21;
    SSE=@(x) sum((vdata-(x(1)+x(2)*(1-x(3)^2).^(-1).*(1-x(3).^(2*hfit)))).^2);
    xfit=fminsearch(SSE,[0.27,0.017,0.99],optimset('TolX',1e-10,'TolFun',1e-12,'MaxIter',20000,'MaxFunEvals',40000));
    fprintf('Figure 3: least-squares fit on ages 23-60: sigma2_alpha+sigma2_eps=%8.4f, sigma2_eta=%8.4f, rho=%8.4f \n',xfit(1),xfit(2),xfit(3))
    fprintf('          STY2004: sigma2_alpha+sigma2_eps=  0.2735, sigma2_eta=  0.0166, rho=  0.9989 \n')
    plotAges=(22:80)';
    hplot=plotAges-21;
    varfit=xfit(1)+xfit(2)*(1-xfit(3).^(2*hplot))/(1-xfit(3)^2);
    varSTY=0.2735+0.0166*(1-0.9989.^(2*hplot))/(1-0.9989^2);
    fig=figure(3); clf
    hl_(1)=plot(PSID.ages,PSID.varlogearn,'-k','LineWidth',1.5);
    hold on
    hl_(2)=plot(plotAges,varfit,'--k','LineWidth',1.5);
    hl_(3)=plot(plotAges,varSTY,':k','LineWidth',1.5);
    hl_(4)=plot([23,42,60],PSID.varlogearn(ismember(PSID.ages,[23,42,60])),'*k','MarkerSize',10); % the three ages STY2004 match (NBER WP 7995, Appendix A)
    xlim([20,80]); ylim([0.1,1])
    xlabel('Age'); ylabel('Variance of Log')
    % hand-drawn key, top left (see Figure 1)
    KeyNames_={'PSID earnings','Eqn (3), fitted to ages 23-60','Eqn (3), STY2004 parameter values','Ages 23, 42, 60 (STY2004 matched ages)'};
    xl_=xlim; yl_=ylim;
    for ll_=1:length(hl_)
        yy_=yl_(2)-(yl_(2)-yl_(1))*0.06*ll_;
        line(xl_(1)+(xl_(2)-xl_(1))*[0.03,0.10],[yy_,yy_],'Color',hl_(ll_).Color,'LineStyle',hl_(ll_).LineStyle,'LineWidth',hl_(ll_).LineWidth);
        line(xl_(1)+(xl_(2)-xl_(1))*0.065,yy_,'Color',hl_(ll_).Color,'LineStyle','none','Marker',hl_(ll_).Marker,'MarkerSize',hl_(ll_).MarkerSize);
        text(xl_(1)+(xl_(2)-xl_(1))*0.12,yy_,KeyNames_{ll_},'FontSize',9,'VerticalAlignment','middle');
    end
    hold off
    clear hl_
    saveas(fig,['./SavedOutput/Graphs/',savename,'_Figure3.png'])

    FID=fopen(['./SavedOutput/LatexInputs/',savename,'_Numbers_Data.tex'],'w');
    fprintf(FID,'\\newcommand{\\STYfitsigaeps}{%8.4f}\n',xfit(1));
    fprintf(FID,'\\newcommand{\\STYfitsigeta}{%8.4f}\n',xfit(2));
    fprintf(FID,'\\newcommand{\\STYfitrho}{%8.4f}\n',xfit(3));
    fprintf(FID,'\\newcommand{\\STYdatariseC}{%8.3f}\n',CEX.varlogc(CEX.ages==64)-CEX.varlogc(CEX.ages==27));
    fprintf(FID,'\\newcommand{\\STYdatariseE}{%8.3f}\n',PSID.varlogearn(PSID.ages==64)-PSID.varlogearn(PSID.ages==27));
    fclose(FID);
end

%% Grid sizes
N_j=78; % ages 22 to 99
n_zeta=21; % persistent shock (STY2004: 62)
n_alpha=2; % fixed effect (STY2004: two values)
n_e=2; % transitory shock (STY2004: two values)
n_aneg=250; % asset grid points below zero
n_apos=1000; % asset grid points at or above zero
n_nbar=21; % average lifetime labor endowment, social security economy only (STY2004: up to 20)

%% Parameters
Params.J=N_j;
Params.agej=1:1:N_j;
Params.age=21+Params.agej; % j=1 is age 22
Params.Jr=44; % first retired period, age 65
Jw=Params.Jr-1; % working periods, ages 22-64
Params.Iyears=Jw; % I in eqn (11), the number of working years

% Preferences
Params.gamma=2; % risk aversion
Params.beta=0.955; % discount factor: initial guess, calibrated in doPart(2) so that K/Y=2.7 (STY2004 pg 620: 0.962 in their model)
Params.KdivYtarget=2.7; % STY2004 footnote 6: capital to output 2.7 (their wealth/income target of 3.1)
Params.KdivYtarget_lw=2.7*1.5/3.1; % low-wealth economy: wealth/income 3.1 to 1.5 (STY2004 Section 4.1), applied to K/Y
% Technology
Params.theta=0.4; % capital share
Params.delta=0.109; % depreciation
Params.g=0.015; % growth rate of per-capita wages
% Demographics
Params.n=0.01; % population growth

% Growth-adjusted discount factor (STY2004 pg 619): beta_hat=beta*(1+g)^(1-gamma), entered as beta*growthdisc
Params.growthdisc=(1+Params.g)^(1-Params.gamma);

% Survival: US females 1991 (SSA period life table, HandInputs/SSA_PeriodLifeTable_Female1991.csv)
LifeTable=readtable('./HandInputs/SSA_PeriodLifeTable_Female1991.csv');
Params.sj=zeros(1,N_j);
for jj=1:N_j-1
    Params.sj(jj)=1-LifeTable.qx(LifeTable.age==Params.age(jj)); % survival from age jj to jj+1
end
Params.sj(N_j)=0; % dead by 100
Params.sjm1=[1,Params.sj(1:end-1)]; % x_h: survival from age h-1 to h, the survivor's premium on the return (newborns hold zero assets)

% Population shares: constant growth n
Params.mewj=ones(1,N_j);
for jj=2:N_j
    Params.mewj(jj)=Params.mewj(jj-1)*Params.sj(jj-1)/(1+Params.n);
end
Params.mewj=Params.mewj/sum(Params.mewj);
AgeWeightParamNames={'mewj'};

% Working-age indicators
Params.I_j=[ones(1,Jw),zeros(1,N_j-Jw)];
Params.I_jplus1=[Params.I_j(2:end),0];

% Earnings process (STY2004 pg 620): rho=1, sigma2_alpha=0.2105, sigma2_eta=0.0161, sigma2_eps=0.0630;
% fixed effect two values +-0.459, transitory shock two values +-0.251 (both iid equiprobable)
Params.rho=1;
Params.sigma2_eta=0.0161;
alpha_grid=[-0.459;0.459];
e_grid=[-0.251;0.251];
pi_e=[0.5;0.5];

% Social security
Params.tau=0; % pension tax, zero in the benchmark
Params.nbarmax=4.1;
% Borrowing constraint: 1 = expected next-period earnings (benchmark), 2 = average earnings W (Figure 6)
Params.borrowconstraint=1;

% Interest rate: in the benchmark r is fixed at the value implied by K/Y=2.7 and beta is calibrated; the social
% security economy and Figure 6 then solve for r given that beta
Params.r=Params.theta/Params.KdivYtarget-Params.delta; % =0.0391 (STY2004: R=1.04)

%% Persistent shock: unit root, discretized with Fella-Gallipoli-Pan (extended Rouwenhorst), z_0=0
% FGP is given the working ages; z is frozen after retirement (identity transition), as it no longer
% matters (B=0: no earnings; social security: only nbar matters).
fgpoptions.parallel=0;
fgpoptions.verbose=0;
[zeta_grid_work,pi_zeta_work,jequaloneDistzeta]=discretizeLifeCycleAR1_FellaGallipoliPan(Params.rho*ones(Jw,1),sqrt(Params.sigma2_eta)*ones(Jw,1),n_zeta,Jw,fgpoptions);
zeta_grid_J=[zeta_grid_work,zeta_grid_work(:,Jw)*ones(1,N_j-Jw)];
pi_zeta_J=zeros(n_zeta,n_zeta,N_j-1);
pi_zeta_J(:,:,1:Jw-1)=pi_zeta_work;
for jj=Jw:N_j-1
    pi_zeta_J(:,:,jj)=eye(n_zeta);
end
% Joint exogenous state (zeta, alpha), zeta varies fastest
n_z=[n_zeta,n_alpha];
z_grid_J=[zeta_grid_J; alpha_grid*ones(1,N_j)];
pi_z_J=zeros(n_zeta*n_alpha,n_zeta*n_alpha,N_j-1);
for jj=1:N_j-1
    pi_z_J(:,:,jj)=kron(eye(n_alpha),pi_zeta_J(:,:,jj));
end

%% kappa_h: expected earnings profile proportional to the PSID mean earnings profile, E(n)=1 across workers
% E[n_h]=exp(kappa_h)*E[exp(alpha)]*E[exp(zeta_h)]*E[exp(e)], with the expectations taken on the
% discretized shocks.
distzeta=zeros(n_zeta,Jw);
distzeta(:,1)=jequaloneDistzeta;
for jj=1:Jw-1
    distzeta(:,jj+1)=pi_zeta_J(:,:,jj)'*distzeta(:,jj);
end
Eexpzeta=sum(distzeta.*exp(zeta_grid_J(:,1:Jw)),1);
Eexpalpha=mean(exp(alpha_grid));
Eexpe=sum(pi_e.*exp(e_grid));
meanprofile=exp(PSID.logmeanearn_smoothed)'; % ages 22-64
meanprofile=meanprofile/(sum(Params.mewj(1:Jw).*meanprofile)/sum(Params.mewj(1:Jw)));
Params.kappa_j=[log(meanprofile)-log(Eexpzeta*Eexpalpha*Eexpe), zeros(1,N_j-Jw)];
Params.kappa_jplus1=[Params.kappa_j(2:end),0];
fprintf('kappa_j at ages 22, 40, 64: %8.4f %8.4f %8.4f \n',Params.kappa_j(1),Params.kappa_j(19),Params.kappa_j(Jw))

%% Asset grid
% Wide enough for the borrowing limit of the most productive worker; cubic spacing puts most points near zero
w_guess=(1-Params.theta)*((Params.r+Params.delta)/Params.theta)^(Params.theta/(Params.theta-1));
maxborrow=max(w_guess*exp(Params.kappa_jplus1(1:Jw-1)+max(alpha_grid)+max(zeta_grid_J(:,1:Jw-1),[],1)));
amin=1.25*maxborrow;
amax=15*maxborrow;
a_neg=-amin*(linspace(1,0,n_aneg+1).^3)';
a_pos=amax*(linspace(0,1,n_apos).^3)';
a_grid=[a_neg(1:end-1); a_pos];
n_a=length(a_grid);
a0index=n_aneg+1; % a_grid(a0index)=0
fprintf('Asset grid: %i points on [%8.2f, %8.2f] \n',n_a,a_grid(1),a_grid(end))

%% Initial distribution: zero assets, zeta from FGP's age-1 distribution, alpha and e equiprobable
jequaloneDist=zeros([n_a,n_zeta,n_alpha,n_e]);
for ee=1:n_e
    for ia=1:n_alpha
        jequaloneDist(a0index,:,ia,ee)=jequaloneDistzeta'*(1/n_alpha)*pi_e(ee);
    end
end

%% Options
vfoptions.n_e=n_e;
vfoptions.e_grid=e_grid;
vfoptions.pi_e=pi_e;
vfoptions.divideandconquer=1;
vfoptions.gridinterplayer=1;
vfoptions.ngridinterp=20;
vfoptions.verbose=0;
simoptions.n_e=n_e;
simoptions.e_grid=e_grid;
simoptions.pi_e=pi_e;
simoptions.gridinterplayer=vfoptions.gridinterplayer;
simoptions.ngridinterp=vfoptions.ngridinterp;

n_d=0;
d_grid=[];
DiscountFactorParamNames={'beta','growthdisc','sj'};
ReturnFn=@(aprime,a,z,alpha,e,r,theta,delta,g,gamma,kappa_j,kappa_jplus1,I_j,I_jplus1,sjm1,borrowconstraint) ...
    STY2004_ReturnFn(aprime,a,z,alpha,e,r,theta,delta,g,gamma,kappa_j,kappa_jplus1,I_j,I_jplus1,sjm1,borrowconstraint);

%% Functions to evaluate
% Capital: all end-of-period savings (incl. those of agents who then die, redistributed by the annuity),
% equal to a/x_h summed over the agents alive at the start of the period
FnsToEvaluate.K=@(aprime,a,z,alpha,e,sjm1) a/sjm1;
% Labor supply in efficiency units
FnsToEvaluate.N=@(aprime,a,z,alpha,e,kappa_j,I_j) I_j*exp(kappa_j+alpha+z+e);

% LifeCycleProfiles evaluates on every grid point, incl. zero-mass states with no feasible choice (deep borrowers with low
% earnings), where c<=0; the floor makes log defined there, and cnonpos (share with c<=0, printed per economy) must be 0
FnsToEvaluate_LCP.logc=@(aprime,a,z,alpha,e,r,theta,delta,g,kappa_j,I_j,sjm1) log(max(a*(1+r)/sjm1+I_j*exp(kappa_j+alpha+z+e)*(1-theta)*((r+delta)/theta)^(theta/(theta-1))-(1+g)*aprime,1e-12));
FnsToEvaluate_LCP.cnonpos=@(aprime,a,z,alpha,e,r,theta,delta,g,kappa_j,I_j,sjm1) (a*(1+r)/sjm1+I_j*exp(kappa_j+alpha+z+e)*(1-theta)*((r+delta)/theta)^(theta/(theta-1))-(1+g)*aprime)<=0;
FnsToEvaluate_LCP.logearn=@(aprime,a,z,alpha,e,kappa_j) kappa_j+alpha+z+e; % log labor endowment; log earnings up to the constant log(W); only meaningful for workers
FnsToEvaluate_LCP.assets=@(aprime,a,z,alpha,e) a;

%% General equilibrium: interest rate equals the marginal product of capital less depreciation
GEPriceParamNames={'r'};
GeneralEqmEqns.CapitalMarket=@(r,K,N,theta,delta) r-(theta*(K/N)^(theta-1)-delta);
heteroagentoptions.fminalgo=5;
heteroagentoptions.fminalgo5.howtoupdate={'CapitalMarket','r',0,0.1}; % positive if r too big, so subtract
heteroagentoptions.toleranceGEcondns=1e-5;
heteroagentoptions.maxiter=300;
heteroagentoptions.verbose=1;

%% doPart(2): benchmark economy, general eqm, Figure 4
if doPart(2)==1
    fprintf('doPart(2): benchmark economy (B=0), calibrate beta so that K/Y=2.7 at r=%8.4f \n',Params.r)
    % With r fixed at theta/2.7-delta, capital market clearing (r = marginal product of capital less
    % depreciation) is the same condition as K/Y=2.7; beta is the unknown, solved by fzero (one equation)
    heteroagentoptions_cal.fminalgo=0;
    heteroagentoptions_cal.toleranceGEcondns=1e-5;
    heteroagentoptions_cal.verbose=1;
    tic;
    [p_eqm,GECondns]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames,n_d,n_a,n_z,N_j,[],pi_z_J,d_grid,a_grid,z_grid_J,ReturnFn,FnsToEvaluate,GeneralEqmEqns,Params,DiscountFactorParamNames,[],[],[],{'beta'},heteroagentoptions_cal,simoptions,vfoptions);
    fprintf('Benchmark calibration: %8.1f seconds \n',toc)
    Params.beta=gather(p_eqm.beta);
    [V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid_J,pi_z_J,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
    StationaryDist=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy,n_d,n_a,n_z,N_j,pi_z_J,Params,simoptions);
    AggVars=EvalFnOnAgentDist_AggVars_FHorz_Case1(StationaryDist,Policy,FnsToEvaluate,Params,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid_J,simoptions);
    LCP_bench=LifeCycleProfiles_FHorz_Case1(StationaryDist,Policy,FnsToEvaluate_LCP,Params,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid_J,simoptions);
    Bench.r=Params.r;
    Bench.beta=Params.beta;
    Bench.w=(1-Params.theta)*((Params.r+Params.delta)/Params.theta)^(Params.theta/(Params.theta-1));
    Bench.K=gather(AggVars.K.Mean);
    Bench.N=gather(AggVars.N.Mean);
    Bench.Y=Bench.K^Params.theta*Bench.N^(1-Params.theta);
    Bench.KdivY=Bench.K/Bench.Y;
    Bench.GECondns=gather(GECondns.CapitalMarket); % GE conditions come back as a struct, one field per equation
    Bench.varlogc=gather(LCP_bench.logc.Variance);
    fprintf('Benchmark: largest share of an age with c<=0 (must be 0): %8.2e \n',max(gather(LCP_bench.cnonpos.Mean)))
    Bench.varlogearn=gather(LCP_bench.logearn.Variance);
    Bench.meanc=gather(LCP_bench.logc.Mean);
    Bench.meanassets=gather(LCP_bench.assets.Mean);
    Bench.massnearborrowlimit=gather(StationaryDist(1,:,:,:,:));
    Bench.massnearborrowlimit=sum(Bench.massnearborrowlimit(:));
    Bench.massattop=gather(StationaryDist(end,:,:,:,:));
    Bench.massattop=sum(Bench.massattop(:));
    fprintf('Benchmark: beta=%8.4f (STY2004: 0.962), r=%8.4f (R=%8.4f), W=%8.4f, K/Y=%8.4f (target 2.7), GE condition %8.2e \n',Bench.beta,Bench.r,1+Bench.r,Bench.w,Bench.KdivY,Bench.GECondns)
    fprintf('Benchmark: mass at the bottom asset grid point %8.2e, at the top %8.2e (both should be ~0) \n',Bench.massnearborrowlimit,Bench.massattop)
    fprintf('Benchmark: Var(log c) at 27 %8.4f, at 64 %8.4f, rise %8.4f (data: %8.4f) \n',Bench.varlogc(6),Bench.varlogc(Jw),Bench.varlogc(Jw)-Bench.varlogc(6),CEX.varlogc(CEX.ages==64)-CEX.varlogc(CEX.ages==27))
    [~,peakj]=max(Bench.meanc(1:N_j));
    fprintf('Benchmark: mean log consumption peaks at age %i, exp(peak-age 23 value)=%8.4f (STY2004 text: peak at 55, ~40%% above 23) \n',Params.age(peakj),exp(Bench.meanc(peakj)-Bench.meanc(2)))
    save('./SavedOutput/STY2004_Benchmark.mat','Bench')
else
    load('./SavedOutput/STY2004_Benchmark.mat','Bench')
end
Params.r=Bench.r;
Params.beta=Bench.beta;

if doPart(2)==1
    % Figure 4
    fig=figure(4); clf
    hl_(1)=plot(Params.age(1:Jw),Bench.varlogearn(1:Jw),'-k','LineWidth',1.5);
    hold on
    hl_(2)=plot(PSID.ages,PSID.varlogearn,'-','Color',[0.5,0.5,0.5],'LineWidth',1.5);
    hl_(3)=plot(Params.age,Bench.varlogc,'-ok','MarkerSize',3,'LineWidth',1);
    hl_(4)=plot(CEX.ages,CEX.varlogc,'--k','LineWidth',1.5);
    xlim([20,80]); ylim([0.1,1])
    xlabel('Age'); ylabel('Cross-Sectional Variance')
    % hand-drawn key, top left (see Figure 1)
    KeyNames_={'Theoretical Earnings','U.S. Earnings','Theoretical Consumption','U.S. Consumption'};
    xl_=xlim; yl_=ylim;
    for ll_=1:length(hl_)
        yy_=yl_(2)-(yl_(2)-yl_(1))*0.06*ll_;
        line(xl_(1)+(xl_(2)-xl_(1))*[0.03,0.10],[yy_,yy_],'Color',hl_(ll_).Color,'LineStyle',hl_(ll_).LineStyle,'LineWidth',hl_(ll_).LineWidth);
        line(xl_(1)+(xl_(2)-xl_(1))*0.065,yy_,'Color',hl_(ll_).Color,'LineStyle','none','Marker',hl_(ll_).Marker,'MarkerSize',hl_(ll_).MarkerSize);
        text(xl_(1)+(xl_(2)-xl_(1))*0.12,yy_,KeyNames_{ll_},'FontSize',9,'VerticalAlignment','middle');
    end
    hold off
    clear hl_
    saveas(fig,['./SavedOutput/Graphs/',savename,'_Figure4.png'])

    FID=fopen(['./SavedOutput/LatexInputs/',savename,'_Numbers_Benchmark.tex'],'w');
    fprintf(FID,'\\newcommand{\\STYbenchr}{%8.4f}\n',Bench.r);
    fprintf(FID,'\\newcommand{\\STYbenchbeta}{%8.4f}\n',Bench.beta);
    fprintf(FID,'\\newcommand{\\STYbenchKY}{%8.3f}\n',Bench.KdivY);
    fprintf(FID,'\\newcommand{\\STYbenchvarcA}{%8.3f}\n',Bench.varlogc(6));
    fprintf(FID,'\\newcommand{\\STYbenchvarcB}{%8.3f}\n',Bench.varlogc(Jw));
    fprintf(FID,'\\newcommand{\\STYbenchriseC}{%8.3f}\n',Bench.varlogc(Jw)-Bench.varlogc(6));
    fclose(FID);
end

%% doPart(3): low-wealth economy and social security economy, Figure 5
if doPart(3)==1
    % Low wealth (STY2004 Section 4.1): "We lower the wealth-income ratio from 3.1 to 1.5 by lowering the discount
    % factor beta from 0.962 to 0.933. All other variables, including the interest rate, are held constant." So beta
    % is calibrated so that K/Y (capital supplied by households, at benchmark prices) falls by the same proportion,
    % 2.7 -> 2.7*1.5/3.1; prices stay at the benchmark, so this is not a general eqm
    fprintf('doPart(3): low-wealth economy, calibrate beta so that K/Y=%8.4f at benchmark prices \n',Params.KdivYtarget_lw)
    Params_lw=Params;
    Params_lw.beta=Params.beta-0.029; % initial guess (STY2004 lower beta by 0.029)
    GeneralEqmEqns_lw.LowWealthTarget=@(K,N,theta,KdivYtarget_lw) (K/N)^(1-theta)-KdivYtarget_lw; % K/Y=(K/N)^(1-theta) with Z=1
    heteroagentoptions_cal.fminalgo=0;
    heteroagentoptions_cal.toleranceGEcondns=1e-5;
    heteroagentoptions_cal.verbose=1;
    [p_eqm_lw,GECondns_lw]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist,AgeWeightParamNames,n_d,n_a,n_z,N_j,[],pi_z_J,d_grid,a_grid,z_grid_J,ReturnFn,FnsToEvaluate,GeneralEqmEqns_lw,Params_lw,DiscountFactorParamNames,[],[],[],{'beta'},heteroagentoptions_cal,simoptions,vfoptions);
    Params_lw.beta=gather(p_eqm_lw.beta);
    LowWealth.beta=Params_lw.beta;
    LowWealth.GECondns=gather(GECondns_lw.LowWealthTarget);
    fprintf('Low wealth: beta=%8.4f (benchmark %8.4f; STY2004 0.933 vs 0.962), condition %8.2e \n',LowWealth.beta,Bench.beta,LowWealth.GECondns)
    [V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid_J,pi_z_J,ReturnFn,Params_lw,DiscountFactorParamNames,[],vfoptions);
    StationaryDist=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy,n_d,n_a,n_z,N_j,pi_z_J,Params_lw,simoptions);
    AggVars=EvalFnOnAgentDist_AggVars_FHorz_Case1(StationaryDist,Policy,FnsToEvaluate,Params_lw,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid_J,simoptions);
    LCP_lw=LifeCycleProfiles_FHorz_Case1(StationaryDist,Policy,FnsToEvaluate_LCP,Params_lw,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid_J,simoptions);
    LowWealth.K=gather(AggVars.K.Mean);
    LowWealth.N=gather(AggVars.N.Mean);
    LowWealth.KdivY=LowWealth.K/(LowWealth.K^Params.theta*LowWealth.N^(1-Params.theta)); % output at the household-side K (prices are not cleared)
    LowWealth.varlogc=gather(LCP_lw.logc.Variance);
    fprintf('Low wealth: largest share of an age with c<=0 (must be 0): %8.2e \n',max(gather(LCP_lw.cnonpos.Mean)))
    LowWealth.meanassets=gather(LCP_lw.assets.Mean);
    fprintf('Low wealth: K/Y=%8.4f (benchmark %8.4f); Var(log c) relative to benchmark, averaged over ages 22-99: %8.4f \n',LowWealth.KdivY,Bench.KdivY,mean(LowWealth.varlogc./Bench.varlogc))
    fprintf('Low wealth: rise in Var(log c) 27 to 64: %8.4f (benchmark %8.4f) \n',LowWealth.varlogc(Jw)-LowWealth.varlogc(6),Bench.varlogc(Jw)-Bench.varlogc(6))
    clear V Policy StationaryDist

    % Social security economy (STY2004 Section 4.2): nbar as an experienceassetze, general eqm in r and tau
    fprintf('doPart(3): social security economy, general eqm \n')
    nbar_grid=unique([linspace(0,0.3,4), linspace(0.3,2,10), linspace(2,Params.nbarmax,9)])'; % bend points of B(nbar) are grid points
    if length(nbar_grid)~=n_nbar
        error('nbar_grid has %i points, n_nbar is %i',length(nbar_grid),n_nbar)
    end
    n_a_SS=[n_a,n_nbar];
    a_grid_SS=[a_grid; nbar_grid];
    n_d_SS=1; % dummy decision required by experienceassetze
    d_grid_SS=0;
    jequaloneDist_SS=zeros([n_a,n_nbar,n_zeta,n_alpha,n_e]);
    for ee=1:n_e
        for ia=1:n_alpha
            jequaloneDist_SS(a0index,1,:,ia,ee)=jequaloneDistzeta'*(1/n_alpha)*pi_e(ee);
        end
    end
    vfoptions_SS=vfoptions;
    vfoptions_SS.experienceassetze=1;
    vfoptions_SS.aprimeFn=@(d,nbar,z,alpha,e,kappa_j,I_j,Iyears,nbarmax) STY2004_aprimeFn_nbar(d,nbar,z,alpha,e,kappa_j,I_j,Iyears,nbarmax);
    vfoptions_SS.lowmemory=1;
    simoptions_SS=simoptions;
    simoptions_SS.experienceassetze=1;
    simoptions_SS.aprimeFn=vfoptions_SS.aprimeFn;
    simoptions_SS.a_grid=a_grid_SS;
    simoptions_SS.d_grid=d_grid_SS;
    simoptions_SS.z_grid=z_grid_J;
    ReturnFn_SS=@(d,aprime,a,nbar,z,alpha,e,r,theta,delta,g,gamma,kappa_j,kappa_jplus1,I_j,I_jplus1,sjm1,tau) ...
        STY2004_ReturnFn_SS(d,aprime,a,nbar,z,alpha,e,r,theta,delta,g,gamma,kappa_j,kappa_jplus1,I_j,I_jplus1,sjm1,tau);

    FnsToEvaluate_SS.K=@(d,aprime,a,nbar,z,alpha,e,sjm1) a/sjm1;
    FnsToEvaluate_SS.N=@(d,aprime,a,nbar,z,alpha,e,kappa_j,I_j) I_j*exp(kappa_j+alpha+z+e);
    % Pension B(nbar) of eqn (14) (as STY2004_ReturnFn_SS), in units of W
    FnsToEvaluate_SS.PensionSpending=@(d,aprime,a,nbar,z,alpha,e,I_j) (1-I_j)*(0.9*min(nbar,0.3)+0.32*max(min(nbar,2)-0.3,0)+0.15*max(min(nbar,4.1)-2,0));
    FnsToEvaluate_SS_LCP.logc=@(d,aprime,a,nbar,z,alpha,e,r,theta,delta,g,kappa_j,I_j,sjm1,tau) log(max(a*(1+r)/sjm1+I_j*exp(kappa_j+alpha+z+e)*(1-tau)*(1-theta)*((r+delta)/theta)^(theta/(theta-1))+(1-I_j)*(0.9*min(nbar,0.3)+0.32*max(min(nbar,2)-0.3,0)+0.15*max(min(nbar,4.1)-2,0))*(1-theta)*((r+delta)/theta)^(theta/(theta-1))-(1+g)*aprime,1e-12)); % floor: see FnsToEvaluate_LCP.logc
    FnsToEvaluate_SS_LCP.cnonpos=@(d,aprime,a,nbar,z,alpha,e,r,theta,delta,g,kappa_j,I_j,sjm1,tau) (a*(1+r)/sjm1+I_j*exp(kappa_j+alpha+z+e)*(1-tau)*(1-theta)*((r+delta)/theta)^(theta/(theta-1))+(1-I_j)*(0.9*min(nbar,0.3)+0.32*max(min(nbar,2)-0.3,0)+0.15*max(min(nbar,4.1)-2,0))*(1-theta)*((r+delta)/theta)^(theta/(theta-1))-(1+g)*aprime)<=0;
    FnsToEvaluate_SS_LCP.logearn=@(d,aprime,a,nbar,z,alpha,e,kappa_j) kappa_j+alpha+z+e;
    FnsToEvaluate_SS_LCP.assets=@(d,aprime,a,nbar,z,alpha,e) a;
    FnsToEvaluate_SS_LCP.nbar=@(d,aprime,a,nbar,z,alpha,e) nbar;

    GEPriceParamNames_SS={'r','tau'};
    GeneralEqmEqns_SS.CapitalMarket=@(r,K,N,theta,delta) r-(theta*(K/N)^(theta-1)-delta);
    GeneralEqmEqns_SS.PensionBalance=@(tau,PensionSpending,N) tau-PensionSpending/N; % tau*W*N = W*int(B), W cancels
    heteroagentoptions_SS=heteroagentoptions;
    heteroagentoptions_SS.fminalgo5.howtoupdate={'CapitalMarket','r',0,0.1; 'PensionBalance','tau',0,0.5};

    Params_SS=Params;
    Params_SS.tau=0.1; % initial guess
    tic;
    [p_eqm_SS,GECondns_SS]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist_SS,AgeWeightParamNames,n_d_SS,n_a_SS,n_z,N_j,[],pi_z_J,d_grid_SS,a_grid_SS,z_grid_J,ReturnFn_SS,FnsToEvaluate_SS,GeneralEqmEqns_SS,Params_SS,DiscountFactorParamNames,[],[],[],GEPriceParamNames_SS,heteroagentoptions_SS,simoptions_SS,vfoptions_SS);
    fprintf('Social security general eqm: %8.1f seconds \n',toc)
    Params_SS.r=gather(p_eqm_SS.r);
    Params_SS.tau=gather(p_eqm_SS.tau);
    [V,Policy]=ValueFnIter_Case1_FHorz(n_d_SS,n_a_SS,n_z,N_j,d_grid_SS,a_grid_SS,z_grid_J,pi_z_J,ReturnFn_SS,Params_SS,DiscountFactorParamNames,[],vfoptions_SS);
    StationaryDist=StationaryDist_FHorz_Case1(jequaloneDist_SS,AgeWeightParamNames,Policy,n_d_SS,n_a_SS,n_z,N_j,pi_z_J,Params_SS,simoptions_SS);
    AggVars=EvalFnOnAgentDist_AggVars_FHorz_Case1(StationaryDist,Policy,FnsToEvaluate_SS,Params_SS,[],n_d_SS,n_a_SS,n_z,N_j,d_grid_SS,a_grid_SS,z_grid_J,simoptions_SS);
    LCP_SS=LifeCycleProfiles_FHorz_Case1(StationaryDist,Policy,FnsToEvaluate_SS_LCP,Params_SS,[],n_d_SS,n_a_SS,n_z,N_j,d_grid_SS,a_grid_SS,z_grid_J,simoptions_SS);
    SocSec.r=Params_SS.r;
    SocSec.tau=Params_SS.tau;
    SocSec.K=gather(AggVars.K.Mean);
    SocSec.N=gather(AggVars.N.Mean);
    SocSec.KdivY=SocSec.K/(SocSec.K^Params.theta*SocSec.N^(1-Params.theta));
    SocSec.GECondns=[gather(GECondns_SS.CapitalMarket),gather(GECondns_SS.PensionBalance)];
    SocSec.varlogc=gather(LCP_SS.logc.Variance);
    fprintf('Social security: largest share of an age with c<=0 (must be 0): %8.2e \n',max(gather(LCP_SS.cnonpos.Mean)))
    SocSec.varlogearn=gather(LCP_SS.logearn.Variance);
    SocSec.meanassets=gather(LCP_SS.assets.Mean);
    SocSec.meannbar=gather(LCP_SS.nbar.Mean);
    SocSec.massattopnbar=gather(StationaryDist(:,end,:,:,:,Params.Jr));
    SocSec.massattopnbar=sum(SocSec.massattopnbar(:))/Params.mewj(Params.Jr); % share of 65-year-olds at the 4.1 cap
    fprintf('Social security: r=%8.4f, tau=%8.4f, K/Y=%8.4f, GE conditions %8.2e %8.2e \n',SocSec.r,SocSec.tau,SocSec.KdivY,SocSec.GECondns)
    fprintf('Social security: mean nbar at 65 %8.4f (should be ~1), share at the 4.1 cap %8.4f \n',SocSec.meannbar(Params.Jr),SocSec.massattopnbar)
    fprintf('Social security: rise in Var(log c) 27 to 64: %8.4f (benchmark %8.4f, data %8.4f) \n',SocSec.varlogc(Jw)-SocSec.varlogc(6),Bench.varlogc(Jw)-Bench.varlogc(6),CEX.varlogc(CEX.ages==64)-CEX.varlogc(CEX.ages==27))
    clear V Policy StationaryDist
    save('./SavedOutput/STY2004_Fig5.mat','LowWealth','SocSec')

    % Figure 5
    fig=figure(5); clf
    hl_(1)=plot(Params.age(1:Jw),Bench.varlogearn(1:Jw),'-k','LineWidth',1.5);
    hold on
    hl_(2)=plot(Params.age,LowWealth.varlogc,':k','LineWidth',1.5);
    hl_(3)=plot(Params.age,Bench.varlogc,'-ok','MarkerSize',3,'LineWidth',1);
    hl_(4)=plot(Params.age,SocSec.varlogc,'-^k','MarkerSize',3,'LineWidth',1);
    hl_(5)=plot(CEX.ages,CEX.varlogc,'--k','LineWidth',1.5);
    xlim([20,80]); ylim([0.1,1])
    xlabel('Age'); ylabel('Cross-Sectional Variance of Consumption')
    % hand-drawn key, top left (see Figure 1)
    KeyNames_={'Theoretical Earnings','Low-wealth Economy','Benchmark Consumption','Social Security Economy','U.S. Consumption'};
    xl_=xlim; yl_=ylim;
    for ll_=1:length(hl_)
        yy_=yl_(2)-(yl_(2)-yl_(1))*0.06*ll_;
        line(xl_(1)+(xl_(2)-xl_(1))*[0.03,0.10],[yy_,yy_],'Color',hl_(ll_).Color,'LineStyle',hl_(ll_).LineStyle,'LineWidth',hl_(ll_).LineWidth);
        line(xl_(1)+(xl_(2)-xl_(1))*0.065,yy_,'Color',hl_(ll_).Color,'LineStyle','none','Marker',hl_(ll_).Marker,'MarkerSize',hl_(ll_).MarkerSize);
        text(xl_(1)+(xl_(2)-xl_(1))*0.12,yy_,KeyNames_{ll_},'FontSize',9,'VerticalAlignment','middle');
    end
    hold off
    clear hl_
    saveas(fig,['./SavedOutput/Graphs/',savename,'_Figure5.png'])

    FID=fopen(['./SavedOutput/LatexInputs/',savename,'_Numbers_Fig5.tex'],'w');
    fprintf(FID,'\\newcommand{\\STYlwKY}{%8.3f}\n',LowWealth.KdivY);
    fprintf(FID,'\\newcommand{\\STYlwbeta}{%8.4f}\n',LowWealth.beta);
    fprintf(FID,'\\newcommand{\\STYlwriseC}{%8.3f}\n',LowWealth.varlogc(Jw)-LowWealth.varlogc(6));
    fprintf(FID,'\\newcommand{\\STYssr}{%8.4f}\n',SocSec.r);
    fprintf(FID,'\\newcommand{\\STYsstau}{%8.4f}\n',SocSec.tau);
    fprintf(FID,'\\newcommand{\\STYssKY}{%8.3f}\n',SocSec.KdivY);
    fprintf(FID,'\\newcommand{\\STYssriseC}{%8.3f}\n',SocSec.varlogc(Jw)-SocSec.varlogc(6));
    fclose(FID);
end

%% doPart(4): persistence sweep, Figure 6
% STY2004 Section 4.4.1, Fig 6: B=0, borrowing limit -W (average earnings per worker); for each rho the
% conditional variance sigma2_eta is set so that Var(zeta_h), averaged over the working ages, equals the
% benchmark's (rho=1, sigma2_eta=0.0161); sigma2_alpha and sigma2_eps unchanged. kappa_h is re-set for each
% rho so that the expected earnings profile is still the PSID one with E(n)=1. General eqm in r, beta fixed.
if doPart(4)==1
    fprintf('doPart(4): persistence sweep \n')
    rhovec=[0,0.1,0.25,0.4,0.5,0.6,0.75,0.85,0.9,0.91,0.93,0.95,0.97,0.98,0.99,1];
    targetVarZeta=mean(0.0161*(1:Jw)); % benchmark Var(zeta_h)=0.0161*h, h=1 at age 22
    if exist('./SavedOutput/STY2004_Fig6.mat','file')
        load('./SavedOutput/STY2004_Fig6.mat','Fig6')
    else
        Fig6.rhovec=rhovec;
        Fig6.done=zeros(1,length(rhovec));
        Fig6.r=nan(1,length(rhovec));
        Fig6.sigma2_eta=nan(1,length(rhovec));
        Fig6.varlogc=nan(N_j,length(rhovec));
        Fig6.varlogearn=nan(N_j,length(rhovec));
        Fig6.GECondns=nan(1,length(rhovec));
    end
    Params_rho=Params;
    Params_rho.borrowconstraint=2;
    for rr=length(rhovec):-1:1 % from rho=1 down, warm-starting r from the neighbour
        if Fig6.done(rr)==1
            Params_rho.r=Fig6.r(rr);
            continue
        end
        rho=rhovec(rr);
        sumrho=zeros(1,Jw);
        for hh=1:Jw
            sumrho(hh)=sum(rho.^(2*(0:hh-1)));
        end
        sigma2_eta_rho=targetVarZeta/mean(sumrho);
        [zeta_grid_work_rho,pi_zeta_work_rho,jequaloneDistzeta_rho]=discretizeLifeCycleAR1_FellaGallipoliPan(rho*ones(Jw,1),sqrt(sigma2_eta_rho)*ones(Jw,1),n_zeta,Jw,fgpoptions);
        zeta_grid_J_rho=[zeta_grid_work_rho,zeta_grid_work_rho(:,Jw)*ones(1,N_j-Jw)];
        pi_zeta_J_rho=zeros(n_zeta,n_zeta,N_j-1);
        pi_zeta_J_rho(:,:,1:Jw-1)=pi_zeta_work_rho;
        for jj=Jw:N_j-1
            pi_zeta_J_rho(:,:,jj)=eye(n_zeta);
        end
        z_grid_J_rho=[zeta_grid_J_rho; alpha_grid*ones(1,N_j)];
        pi_z_J_rho=zeros(n_zeta*n_alpha,n_zeta*n_alpha,N_j-1);
        for jj=1:N_j-1
            pi_z_J_rho(:,:,jj)=kron(eye(n_alpha),pi_zeta_J_rho(:,:,jj));
        end
        distzeta_rho=zeros(n_zeta,Jw);
        distzeta_rho(:,1)=jequaloneDistzeta_rho;
        for jj=1:Jw-1
            distzeta_rho(:,jj+1)=pi_zeta_J_rho(:,:,jj)'*distzeta_rho(:,jj);
        end
        Eexpzeta_rho=sum(distzeta_rho.*exp(zeta_grid_J_rho(:,1:Jw)),1);
        Params_rho.kappa_j=[log(meanprofile)-log(Eexpzeta_rho*Eexpalpha*Eexpe), zeros(1,N_j-Jw)];
        Params_rho.kappa_jplus1=[Params_rho.kappa_j(2:end),0];
        jequaloneDist_rho=zeros([n_a,n_zeta,n_alpha,n_e]);
        for ee=1:n_e
            for ia=1:n_alpha
                jequaloneDist_rho(a0index,:,ia,ee)=jequaloneDistzeta_rho'*(1/n_alpha)*pi_e(ee);
            end
        end
        fprintf('rho=%6.3f: sigma2_eta=%8.5f \n',rho,sigma2_eta_rho)
        [p_eqm_rho,GECondns_rho]=HeteroAgentStationaryEqm_Case1_FHorz(jequaloneDist_rho,AgeWeightParamNames,n_d,n_a,n_z,N_j,[],pi_z_J_rho,d_grid,a_grid,z_grid_J_rho,ReturnFn,FnsToEvaluate,GeneralEqmEqns,Params_rho,DiscountFactorParamNames,[],[],[],GEPriceParamNames,heteroagentoptions,simoptions,vfoptions);
        Params_rho.r=gather(p_eqm_rho.r);
        [V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid_J_rho,pi_z_J_rho,ReturnFn,Params_rho,DiscountFactorParamNames,[],vfoptions);
        StationaryDist=StationaryDist_FHorz_Case1(jequaloneDist_rho,AgeWeightParamNames,Policy,n_d,n_a,n_z,N_j,pi_z_J_rho,Params_rho,simoptions);
        LCP_rho=LifeCycleProfiles_FHorz_Case1(StationaryDist,Policy,FnsToEvaluate_LCP,Params_rho,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid_J_rho,simoptions);
        Fig6.r(rr)=Params_rho.r;
        Fig6.sigma2_eta(rr)=sigma2_eta_rho;
        Fig6.varlogc(:,rr)=gather(LCP_rho.logc.Variance)';
        fprintf('rho=%6.3f: largest share of an age with c<=0 (must be 0): %8.2e \n',rho,max(gather(LCP_rho.cnonpos.Mean)))
        Fig6.varlogearn(:,rr)=gather(LCP_rho.logearn.Variance)';
        Fig6.GECondns(rr)=gather(GECondns_rho.CapitalMarket);
        Fig6.done(rr)=1;
        fprintf('rho=%6.3f: r=%8.4f, rise in Var(log c) 27 to 64 %8.4f \n',rho,Fig6.r(rr),Fig6.varlogc(Jw,rr)-Fig6.varlogc(6,rr))
        clear V Policy StationaryDist
        save('./SavedOutput/STY2004_Fig6.mat','Fig6')
    end

    Fig6.rise=Fig6.varlogc(Jw,:)-Fig6.varlogc(6,:);
    datarise=CEX.varlogc(CEX.ages==64)-CEX.varlogc(CEX.ages==27);
    fig=figure(6); clf
    hl_(1)=plot(Fig6.rhovec,Fig6.rise,'-k','LineWidth',1.5);
    hold on
    hl_(2)=plot([0,1],[datarise,datarise],'--k','LineWidth',1.5);
    xlim([0,1]); ylim([0,0.4])
    xticks([0,0.25,0.5,0.75,0.91,1])
    xlabel('Persistence \rho'); title('Rise in Consumption Inequality') % in the title: as a y-label it sits on the tick labels on the headless GPU machine
    % hand-drawn key, top left (see Figure 1)
    KeyNames_={'Model','Rise in U.S. Consumption inequality'};
    xl_=xlim; yl_=ylim;
    for ll_=1:length(hl_)
        yy_=yl_(2)-(yl_(2)-yl_(1))*0.06*ll_;
        line(xl_(1)+(xl_(2)-xl_(1))*[0.03,0.10],[yy_,yy_],'Color',hl_(ll_).Color,'LineStyle',hl_(ll_).LineStyle,'LineWidth',hl_(ll_).LineWidth);
        text(xl_(1)+(xl_(2)-xl_(1))*0.12,yy_,KeyNames_{ll_},'FontSize',9,'VerticalAlignment','middle');
    end
    hold off
    clear hl_
    saveas(fig,['./SavedOutput/Graphs/',savename,'_Figure6.png'])
    [~,peakrr]=max(Fig6.rise);
    fprintf('Figure 6: rise peaks at rho=%6.3f (STY2004: about 0.98); smallest rho at which the rise reaches the data rise: ',Fig6.rhovec(peakrr))
    above=find(Fig6.rise>=datarise,1,'first');
    if isempty(above)
        fprintf('none (STY2004: 0.91) \n')
    else
        fprintf('%6.3f (STY2004: 0.91) \n',Fig6.rhovec(above))
    end

    FID=fopen(['./SavedOutput/LatexInputs/',savename,'_Numbers_Fig6.tex'],'w');
    fprintf(FID,'\\newcommand{\\STYfigsixpeakrho}{%6.2f}\n',Fig6.rhovec(peakrr));
    fclose(FID);
end

if Params.headlessFigures==1
    set(0,'DefaultFigureVisible','on');
end
fprintf('StoreslettenTelmerYaron2004: run finished (doPart=%s)\n',mat2str(doPart))
diary off
