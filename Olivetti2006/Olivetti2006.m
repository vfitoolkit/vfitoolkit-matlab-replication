% Replication of Olivetti (2006) - Changes in women's hours of market work: The role of returns to experience
% Review of Economic Dynamics 9, 557-587.
%
% Married couple, no uncertainty, four 10-year periods (ages 20-29, 30-39, 40-49, 50-59).
% Two decision variables: wife's and husband's market hours (nf, nm), as fractions of the time endowment
% One standard endogenous state: assets (a); the lifetime budget of Section 3 lets the couple borrow freely
% Two experience assets: wife's and husband's human capital (hf, hm), h'=f(n,h) by learning-by-doing
% Childcare (mother's time cctf and market goods s, periods 2 and 3 only) is a static choice, solved inside the ReturnFn
%
% Footnote 33 rescales the annual human capital law to the 10-year period. Read literally (iterate the yearly law ten
% times at constant hours) it makes men's wages grow about six-fold by age 50-59 at the data's hours, against 1.3 in
% Table A.2, so the paper's own Figure 3 cannot come from footnote 33 and Table 1 as printed. Four readings are coded
% (Params.HCreading, see Olivetti2006_aprimeFn): 1 = footnote 33 literally, eq (*); 2 = the yearly factor of eq (*) once
% per period; 3 = footnote 33 applied to the estimated log form, eq (**). Reading 2 is the one closest to the 1970s data
% and is used for the main results (doPart(1)); readings 1 and 3 are reported in an appendix (doPart(2)). Reading 4 =
% the estimated equation with its own estimated intercept in place of ln(1-delta), with our own PSID estimates (doPart(9)).

%% Run infrastructure (diary, paths, output folders)
diary off
if exist('./Olivetti2006_Diary.txt','file'), delete('./Olivetti2006_Diary.txt'); end
diary ./Olivetti2006_Diary.txt

addpath('./Olivetti2006subcodes');

% To run on server, we need to tell Matlab where to find VFI Toolkit
if exist('./VFIToolkit-matlab','dir'); addpath(genpath('./VFIToolkit-matlab/')); end

if ~exist('SavedOutput','dir'); mkdir('SavedOutput'); end
if ~exist('./SavedOutput/Graphs','dir'); mkdir('./SavedOutput/Graphs'); end
if ~exist('./SavedOutput/LatexInputs','dir'); mkdir('./SavedOutput/LatexInputs'); end

headlessFigures=1; % render figures offscreen (needed for headless MATLAB on the server); PNGs still saved
if headlessFigures==1
    set(0,'DefaultFigureVisible','off');
end

% doPart(1): main results, human capital reading 2: 1970s baseline at the Table 2 parameters (Figure 3), Experiment 1
%            (1990s returns to experience, Section 6.1.1) and Experiment 2 (1990s gender wage gap, Section 6.1.2)
%            -> Tables 3 and 4 (Figures 3, 4 and 5 are drawn by doPart(3)).               -> SavedOutput/Olivetti2006_main.mat
% doPart(2): appendix: 1970s baseline under readings 1 and 3 (Figures A1 and A2 by doPart(3)), distance of all
%            three readings to the Table A.2 1970s profiles (needs doPart(1)'s baseline). -> SavedOutput/Olivetti2006_appendix.mat
% doPart(3): figures and LaTeX inputs from the saved results of doPart(1), doPart(2), doPart(8) and doPart(9) (no solving)
%            -> SavedOutput/Graphs/, SavedOutput/LatexInputs/
% doPart(4): Census data, Figures 1 and 2: 1970 and 1990 Census (IPUMS USA), weekly hours per person by age and group
%            (no solving; censusdataload below says whether to pull the data from IPUMS or use the saved profiles)
%            -> SavedOutput/Olivetti2006_Census.mat, SavedOutput/Graphs/
% doPart(5): PSID data, Tables A.2, A.1 and 1 (no solving; psiddataload below)
%            -> SavedOutput/Olivetti2006_PSIDTables_<datatype>.mat, SavedOutput/LatexInputs/; printed to its own diary,
%            Olivetti2006_PSID_Diary_<datatype>.txt, not to the main diary
% doPart(6): units of earnings: the reading 2 baseline with earnings in ten-year dollars (earningsscale=50000, i.e.
%            5000 hours a year times 10 years) instead of the budget as printed (earningsscale=1); only the childcare
%            trade-off between the mother's time and market childcare can change. -> SavedOutput/Olivetti2006_earningsscale.mat
% doPart(7): grid check: the reading 2 baseline, Experiment 1 and Experiment 2 on (a) human capital grids of 11 points
%            instead of 21, and (b) the same with hours grids of 25-hour steps instead of 50 (wife 101 points on
%            [0,2500], husband 41 points on [1250,2250] hours, which covers the model's men). Compares Table 3 and the
%            distance to the data with doPart(1)'s. -> SavedOutput/Olivetti2006_gridcheck.mat
% doParts 6 and 7 compare with doPart(1)'s results, loaded from SavedOutput/Olivetti2006_main.mat if doPart(1)=0.
% doPart(8): recalibration of the reading 2 baseline to the 1970s hours and wage profiles, as in the paper's Section 5
%            (alpham, alphaf, A, b, rho, gamma_2, gamma_3; on gridconfig 2), then Experiments 1 and 2 from the
%            recalibrated baseline. Self-contained (does not need the other parts). -> SavedOutput/Olivetti2006_recalib.mat
% doPart(9): human capital reading 4, the estimated law of motion with its estimated intercept, using our own PSID
%            Table 1 estimates (needs doPart(5)'s SavedOutput/Olivetti2006_PSIDTables_<psiddatatype>.mat): 1970s
%            baseline, Experiment 1 (1990s eta; and 1990s eta and intercept), Experiment 2. -> SavedOutput/Olivetti2006_reading4.mat
doPart=[1,1,1,1,0,1,1,1,1]; % doPart(5) off: it reruns the PSID regressions on the imported PSID (run with rawdata 2026-12-04 and 2026-12-09)
% doPart(5): psiddatatype is 'randomize' (a randomized copy of the PSID, ImportPSIDdata options.datatype, to build and
% debug the codes on) or 'rawdata' (the PSID itself, run once for the final results). Every PSID output has the
% datatype in its name.
psiddatatype='rawdata';
% doPart(5): 1 imports the PSID extract (ImportPSIDdata) and saves the imported variables to
% ./Data/Olivetti2006_PSIDimported_<datatype>.mat; 0 loads that file
psiddataload=0;
% doPart(4): 2 pulls the Census extract from IPUMS (needs an IPUMS API key, see doPart(4)) into ./Data/Census,
% 1 reads the extract already in ./Data/Census; both compute the profiles and save them. 0 loads the saved profiles
% (SavedOutput/Olivetti2006_Census.mat).
censusdataload=0;

%% Grid sizes
% The hours and human capital grids are set for each run in the run loop below (gridconfig): gridconfig 1 is the main
% grids, 2 and 3 are doPart(7)'s grid check.
%   gridconfig 1: wife's hours 51 points on [0,0.5] (0 to 2500 annual hours, steps of 50; 1970s women 650-970 hours),
%                 husband's hours 36 points on [0.25,0.6] (1250 to 3000 hours, steps of 50; 1970s men 2060-2270 hours),
%                 human capital 21 points each (ranges, grids and sizes are my choice; the paper does not give a
%                 solution method or grids)
%   gridconfig 2: as 1, with human capital 11 points each
%   gridconfig 3: as 2, with hours steps of 25: wife 101 points on [0,0.5], husband 41 points on [0.25,0.45] (1250 to
%                 2250 hours; the model's men work 1600-1660 hours under reading 2)
n_assets=51;
N_j=4;
n_z=0;
z_grid=[];
pi_z=[];

%% Parameters (Table 2; Table 1 for the human capital production function)
Params.J=N_j;
Params.agej=1:1:N_j;

% Rental rates
Params.r=0.05; % annual
Params.R=(1+Params.r)^10-1; % 10-year (Section 5: 'The compounded interest over the ten years period is therefore equal to 0.62')
Params.beta=1/(1+Params.R); % Section 5
Params.pif=9.08; % Table 2 (Section 5 text rounds to 9.1)
Params.pim=13.05; % Table 2 (Section 5 text rounds to 13.1)
% Earnings in the budget: wage times hours as a fraction of the time endowment, as printed (1); doPart(6) uses 50000
% (5000 hours a year times 10 years: ten-year dollars)
Params.earningsscale=1;

% Preferences
Params.alpham=3.02;
Params.alphaf=2.88;
Params.A=25;
Params.b=0.35;

% Childcare production, periods 2 and 3 only (children aged 0-9 and 10-19)
Params.rho=0.75;
Params.gammaj=[0,0.56,0.23,0];

% Human capital production function, Section 4.2 and Table 1 (1970s)
Params.delta=0.2;
Params.psi=0.4;
Params.hoursscale=5000; % model hours (fraction of time) times 5000 = annual hours, footnote 33
Params.eta0f=0.0114;
Params.eta1f=-1.19e-04;
Params.eta2f=-6.29e-07;
Params.eta0m=0.0149;
Params.eta1m=-2.67e-04;
Params.eta2m=4.3e-06;
% Estimated yearly intercept of the law of motion, used only by human capital reading 4 (doPart(9), from our own PSID
% estimates); readings 1-3 use ln(1-delta) instead
Params.chatf=0;
Params.chatm=0;

% Table 1, 1990s (Experiment 1)
eta_1990s=[0.0143, -1.89e-04, 7.43e-07, 0.0158, -2.55e-04, 3.51e-06]; % [eta0f,eta1f,eta2f,eta0m,eta1m,eta2m]
eta_1970s=[Params.eta0f,Params.eta1f,Params.eta2f,Params.eta0m,Params.eta1m,Params.eta2m];
% Section 6.1.2, 1990s rental rates (Experiment 2)
pi_1990s=[10.5,13.3]; % [pif,pim]
pi_1970s=[Params.pif,Params.pim];

% Age weights: one couple, the mass is the same at every age
Params.mewj=ones(1,N_j)/N_j;
AgeWeightParamNames={'mewj'};

DiscountFactorParamNames={'beta'};

ReturnFn=@(nf,nm,aprime,a,hf,hm,agej,J,R,pif,pim,earningsscale,A,alphaf,alpham,b,rho,gammaj) Olivetti2006_ReturnFn(nf,nm,aprime,a,hf,hm,agej,J,R,pif,pim,earningsscale,A,alphaf,alpham,b,rho,gammaj);
aprimeFn=@(nf,nm,hf,hm,whicha,agej,delta,psi,hoursscale,eta0f,eta1f,eta2f,eta0m,eta1m,eta2m,chatf,chatm,HCreading) Olivetti2006_aprimeFn(nf,nm,hf,hm,whicha,agej,delta,psi,hoursscale,eta0f,eta1f,eta2f,eta0m,eta1m,eta2m,chatf,chatm,HCreading);

vfoptions=struct();
vfoptions.experienceasset=2; % the last two endogenous states (hf, hm)
vfoptions.l_dexperienceasset=2; % both decision variables (nf, nm) enter aprimeFn
vfoptions.aprimeFn=aprimeFn;
vfoptions.divideandconquer=1;
vfoptions.gridinterplayer=1;
vfoptions.ngridinterp=5;
vfoptions.verbose=1;

simoptions=struct();
simoptions.experienceasset=vfoptions.experienceasset;
simoptions.l_dexperienceasset=vfoptions.l_dexperienceasset;
simoptions.aprimeFn=aprimeFn;
simoptions.gridinterplayer=vfoptions.gridinterplayer;
simoptions.ngridinterp=vfoptions.ngridinterp;

% Model outputs: annual hours and hourly wages by gender, plus assets choice and hours as fractions (grid checks)
FnsToEvaluate.hoursf=@(nf,nm,aprime,a,hf,hm,hoursscale) hoursscale*nf;
FnsToEvaluate.hoursm=@(nf,nm,aprime,a,hf,hm,hoursscale) hoursscale*nm;
FnsToEvaluate.wagef=@(nf,nm,aprime,a,hf,hm,pif) pif*hf;
FnsToEvaluate.wagem=@(nf,nm,aprime,a,hf,hm,pim) pim*hm;
FnsToEvaluate.nf=@(nf,nm,aprime,a,hf,hm) nf;
FnsToEvaluate.nm=@(nf,nm,aprime,a,hf,hm) nm;
FnsToEvaluate.aprime=@(nf,nm,aprime,a,hf,hm) aprime;
FnsToEvaluate.hf=@(nf,nm,aprime,a,hf,hm) hf;
FnsToEvaluate.hm=@(nf,nm,aprime,a,hf,hm) hm;

%% Data, Table A.2 (married samples, PSID), ages 20-29, 30-39, 40-49, 50-59
Data.hoursm_1970s=[2072.0, 2260.2, 2273.8, 2057.5];
Data.hoursf_1970s=[969.0, 674.0, 708.0, 654.0];
Data.hoursm_1990s=[2202.7, 2299.3, 2286.9, 2048.2];
Data.hoursf_1990s=[1265.7, 1466.0, 1430.4, 1102.3];
Data.wagem_1970s=[13.1, 16.4, 18.4, 17.0];
Data.wagef_1970s=[9.1, 8.2, 8.3, 8.6];
Data.wagem_1990s=[13.3, 19.4, 22.9, 23.7];
Data.wagef_1990s=[10.4, 13.2, 13.4, 10.8];
AgeLabels={'20-29','30-39','40-49','50-59'};

%% Which runs: [HCreading, experiment, earningsscale, gridconfig], experiment 0 = 1970s baseline, 1 = 1990s returns to
% experience, 2 = 1990s gender wage gap; gridconfig as in 'Grid sizes' above.
% runc=1 is doPart(1), the main results under reading 2; runc=2 is doPart(2), the appendix baselines under readings 1
% and 3; runc=3 is doPart(6), earnings in ten-year dollars; runc=4 is doPart(7), the grid check.
if doPart(1)==0 && (doPart(2)==1 || doPart(6)==1 || doPart(7)==1)
    load ./SavedOutput/Olivetti2006_main.mat Results
end
for runc=1:4
    if runc==1
        if doPart(1)==0
            continue
        end
        runlist=[2,0,1,1; 2,1,1,1; 2,2,1,1];
    elseif runc==2
        if doPart(2)==0
            continue
        end
        runlist=[1,0,1,1; 3,0,1,1];
    elseif runc==3
        if doPart(6)==0
            continue
        end
        runlist=[2,0,50000,1];
    else
        if doPart(7)==0
            continue
        end
        runlist=[2,0,1,2; 2,1,1,2; 2,2,1,2; 2,0,1,3; 2,1,1,3; 2,2,1,3];
    end
    for rr=1:size(runlist,1)
        Params.HCreading=runlist(rr,1);
        experiment=runlist(rr,2);
        Params.earningsscale=runlist(rr,3);
        gridconfig=runlist(rr,4);

        % Hours and human capital grids
        if gridconfig==1
            n_nf=51; n_nm=36; n_hf=21; n_hm=21;
            nf_grid=linspace(0,0.5,n_nf)';
            nm_grid=linspace(0.25,0.6,n_nm)';
        elseif gridconfig==2
            n_nf=51; n_nm=36; n_hf=11; n_hm=11;
            nf_grid=linspace(0,0.5,n_nf)';
            nm_grid=linspace(0.25,0.6,n_nm)';
        else
            n_nf=101; n_nm=41; n_hf=11; n_hm=11;
            nf_grid=linspace(0,0.5,n_nf)';
            nm_grid=linspace(0.25,0.45,n_nm)';
        end
        n_d=[n_nf,n_nm];
        n_a=[n_assets,n_hf,n_hm];
        d_grid=[nf_grid; nm_grid];
        simoptions.d_grid=d_grid;

        % Experiment parameters
        if experiment==1
            etavec=eta_1990s;
        else
            etavec=eta_1970s;
        end
        Params.eta0f=etavec(1); Params.eta1f=etavec(2); Params.eta2f=etavec(3);
        Params.eta0m=etavec(4); Params.eta1m=etavec(5); Params.eta2m=etavec(6);
        if experiment==2
            Params.pif=pi_1990s(1); Params.pim=pi_1990s(2);
        else
            Params.pif=pi_1970s(1); Params.pim=pi_1970s(2);
        end

        % Grids for assets and human capital. The readings need different ranges: iterating the yearly law ten times
        % (readings 1 and 3) makes men's human capital grow about ten-fold and women's fall below 0.1; reading 3 has
        % women's human capital fall faster than reading 1 (0.8*exp(x)<0.8+x). Assets are in the units of period
        % earnings (wage times hours as a fraction of time). Each grid has the age-20 state (a=0, h=1) as a grid
        % point, so the initial distribution is a point mass on the grid.
        if Params.HCreading==1
            assets_lb=-60; assets_ub=30;
            hf_lb=0.02; hf_ub=8;
            hm_lb=0.3; hm_ub=15;
        elseif Params.HCreading==2
            assets_lb=-10; assets_ub=15;
            hf_lb=0.3; hf_ub=3;
            hm_lb=0.5; hm_ub=4;
        else
            assets_lb=-60; assets_ub=30;
            hf_lb=0.005; hf_ub=8;
            hm_lb=0.3; hm_ub=15;
        end
        % assets are in the budget's units, so they scale with earningsscale
        assets_lb=Params.earningsscale*assets_lb; assets_ub=Params.earningsscale*assets_ub;
        n_assetsneg=round((n_assets-1)*(-assets_lb)/(assets_ub-assets_lb))+1; % points from assets_lb to 0 (inclusive)
        assets_grid=[linspace(assets_lb,0,n_assetsneg)'; linspace(0,assets_ub,n_assets-n_assetsneg+1)'];
        assets_grid(n_assetsneg+1)=[]; % 0 appears in both halves
        n_hfbelow=round((n_hf-1)*(-log(hf_lb))/(log(hf_ub)-log(hf_lb)))+1; % points from hf_lb to 1 (inclusive)
        hf_grid=[exp(linspace(log(hf_lb),0,n_hfbelow))'; exp(linspace(0,log(hf_ub),n_hf-n_hfbelow+1))'];
        hf_grid(n_hfbelow+1)=[];
        n_hmbelow=round((n_hm-1)*(-log(hm_lb))/(log(hm_ub)-log(hm_lb)))+1;
        hm_grid=[exp(linspace(log(hm_lb),0,n_hmbelow))'; exp(linspace(0,log(hm_ub),n_hm-n_hmbelow+1))'];
        hm_grid(n_hmbelow+1)=[];
        a_grid=[assets_grid; hf_grid; hm_grid];
        simoptions.a_grid=a_grid;

        fprintf('\n=== Olivetti (2006): HCreading=%i, experiment=%i (0=1970s baseline, 1=1990s returns, 2=1990s gender gap), earningsscale=%i, gridconfig=%i === \n',Params.HCreading,experiment,Params.earningsscale,gridconfig)
        fprintf('Grids: hours wife %i points on [%5.3f,%5.3f], husband %i points on [%5.3f,%5.3f]; assets %i, human capital %i x %i \n',n_nf,nf_grid(1),nf_grid(end),n_nm,nm_grid(1),nm_grid(end),n_assets,n_hf,n_hm)
        fprintf('pif=%8.4f, pim=%8.4f, eta0f=%8.5f, eta0m=%8.5f \n',Params.pif,Params.pim,Params.eta0f,Params.eta0m)

        % Solve
        tic;
        [V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
        vftime=toc;
        fprintf('Value function iteration took %8.1f seconds \n',vftime)

        % Age 20: no assets, h=1 for both (Section 5 'Initial condition')
        jequaloneDist=zeros([n_a,1],'gpuArray');
        jequaloneDist(n_assetsneg,n_hfbelow,n_hmbelow)=1;
        fprintf('Grid points of the age-20 state: assets %8.4f, hf %8.4f, hm %8.4f \n',assets_grid(n_assetsneg),hf_grid(n_hfbelow),hm_grid(n_hmbelow))
        fprintf('V at the age-20 state: %12.6f \n',V(n_assetsneg,n_hfbelow,n_hmbelow,1))

        StationaryDist=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy,n_d,n_a,n_z,N_j,pi_z,Params,simoptions);
        AgeConditionalStats=LifeCycleProfiles_FHorz_Case1(StationaryDist,Policy,FnsToEvaluate,Params,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,simoptions);

        % Grid checks along the life cycle (the couple's path; with interpolation the agent distribution sits on
        % neighbouring grid points, so these are means)
        fprintf('Life-cycle path (means) against the grid edges: \n')
        fprintf('  age     nf [%5.3f,%5.3f]   nm [%5.3f,%5.3f]   aprime [%6.1f,%6.1f]   hf [%6.3f,%6.3f]   hm [%6.3f,%6.3f] \n', ...
            nf_grid(1),nf_grid(end),nm_grid(1),nm_grid(end),assets_grid(1),assets_grid(end),hf_grid(1),hf_grid(end),hm_grid(1),hm_grid(end))
        for jj=1:N_j
            fprintf('  %s      %6.4f            %6.4f            %8.3f              %7.4f               %7.4f \n',AgeLabels{jj}, ...
                AgeConditionalStats.nf.Mean(jj),AgeConditionalStats.nm.Mean(jj),AgeConditionalStats.aprime.Mean(jj),AgeConditionalStats.hf.Mean(jj),AgeConditionalStats.hm.Mean(jj))
        end
        % h at the end of period 4 is not a state the couple reaches, so the hf/hm columns are the period 1-4 values

        casename=['HC',num2str(Params.HCreading),'_exp',num2str(experiment)];
        if Params.earningsscale~=1
            casename=[casename,'_es',num2str(Params.earningsscale)];
        end
        if gridconfig~=1
            casename=[casename,'_grid',num2str(gridconfig)];
        end
        Results.(casename).hoursf=gather(AgeConditionalStats.hoursf.Mean);
        Results.(casename).hoursm=gather(AgeConditionalStats.hoursm.Mean);
        Results.(casename).wagef=gather(AgeConditionalStats.wagef.Mean);
        Results.(casename).wagem=gather(AgeConditionalStats.wagem.Mean);
        Results.(casename).aprime=gather(AgeConditionalStats.aprime.Mean);
        Results.(casename).vftime=vftime;
        Results.(casename).Params=Params;
        Results.(casename).assets_grid=assets_grid;
        Results.(casename).hf_grid=hf_grid;
        Results.(casename).hm_grid=hm_grid;

        fprintf('Model profiles: \n')
        fprintf('  age     hours men   hours women   wage men   wage women \n')
        for jj=1:N_j
            fprintf('  %s   %9.1f   %9.1f     %8.2f   %8.2f \n',AgeLabels{jj},Results.(casename).hoursm(jj),Results.(casename).hoursf(jj),Results.(casename).wagem(jj),Results.(casename).wagef(jj))
        end

        clear V Policy StationaryDist
    end

    % Distance of the 1970s baselines to the 1970s data: reading 2 (main text, Figure 3), readings 1 and 3 (appendix,
    % Figures A1 and A2), the reading 2 baseline in ten-year dollars (doPart(6)) and on the check grids (doPart(7))
    if runc==1
        basecases={'HC2_exp0'};
    elseif runc==2
        basecases={'HC1_exp0','HC3_exp0'};
    elseif runc==3
        basecases={'HC2_exp0_es50000'};
    else
        basecases={'HC2_exp0_grid2','HC2_exp0_grid3'};
    end
    for cc=1:numel(basecases)
        casename=basecases{cc};
        % 16 points: hours and wages, men and women, four ages (age 20-29 wages are pinned by pi_g, so 14 are free, Section 6.1)
        logdev=[log(Results.(casename).hoursm./Data.hoursm_1970s), log(Results.(casename).hoursf./Data.hoursf_1970s), ...
            log(Results.(casename).wagem./Data.wagem_1970s), log(Results.(casename).wagef./Data.wagef_1970s)];
        Results.(casename).fitdist=sqrt(mean(logdev.^2));
        fprintf('\n%s (1970s baseline): root mean squared log deviation from the 1970s data = %8.4f \n',casename,Results.(casename).fitdist)
        fprintf('  age     hours men (data)    hours women (data)   wage men (data)   wage women (data) \n')
        for jj=1:N_j
            fprintf('  %s   %7.1f (%7.1f)   %7.1f (%7.1f)    %6.2f (%6.2f)    %6.2f (%6.2f) \n',AgeLabels{jj}, ...
                Results.(casename).hoursm(jj),Data.hoursm_1970s(jj),Results.(casename).hoursf(jj),Data.hoursf_1970s(jj), ...
                Results.(casename).wagem(jj),Data.wagem_1970s(jj),Results.(casename).wagef(jj),Data.wagef_1970s(jj))
        end

    end

    if runc==1
        %% doPart(1): Tables 3 and 4, under reading 2
        fprintf('\n=== doPart(1): experiments under human capital reading 2 === \n')
        base=Results.HC2_exp0;
        exp1=Results.HC2_exp1;
        exp2=Results.HC2_exp2;

        % Table 3: percent change in hours worked per married woman, 1970s to 1990s, by age and over ages 20-59
        % (20-59 is the change in the mean over the four age groups, which reproduces the paper's 75.2 for the data)
        Table3=zeros(3,5);
        Table3(1,:)=100*([Data.hoursf_1990s, mean(Data.hoursf_1990s)]./[Data.hoursf_1970s, mean(Data.hoursf_1970s)]-1);
        Table3(2,:)=100*([exp1.hoursf, mean(exp1.hoursf)]./[base.hoursf, mean(base.hoursf)]-1);
        Table3(3,:)=100*([exp2.hoursf, mean(exp2.hoursf)]./[base.hoursf, mean(base.hoursf)]-1);
        fprintf('\nTable 3: Change in hours worked per married women: Data vs. Model (percentage values) \n')
        fprintf('                          20-29    30-39    40-49    50-59    20-59 \n')
        fprintf('Data (Table A.2)        %7.1f  %7.1f  %7.1f  %7.1f  %7.1f \n',Table3(1,:))
        fprintf('Experiment 1: returns   %7.1f  %7.1f  %7.1f  %7.1f  %7.1f \n',Table3(2,:))
        fprintf('Experiment 2: gender gap%7.1f  %7.1f  %7.1f  %7.1f  %7.1f \n',Table3(3,:))
        fprintf('Paper: Data 35, 117, 102, 68, 75.2; Exp 1 14, 112, 102.6, 97, 72.4; Exp 2 3.8, 20.6, 12.2, 12, 13.5 \n')
        fprintf('(the paper''s 35 for ages 20-29 is not what Table A.2 gives, 1265.7/969-1=30.6%%) \n')
        fprintf('Share of the data''s 20-59 increase accounted for: Experiment 1 %5.1f%%, Experiment 2 %5.1f%% (paper: 96%%, 18%%) \n', ...
            100*Table3(2,5)/Table3(1,5),100*Table3(3,5)/Table3(1,5))

        % Table 4: female/male wage ratio by age, data (1990s) and model (Experiment 1). With one representative couple the
        % hours-weighted average wage of each gender at an age is that spouse's wage.
        Table4=[Data.wagef_1990s./Data.wagem_1990s; exp1.wagef./exp1.wagem]';
        fprintf('\nTable 4: Gender wage differentials by age, actual (1990s, Table A.2) and predicted (Experiment 1) \n')
        fprintf('          Data     Model \n')
        for jj=1:N_j
            fprintf('%s    %6.3f   %6.3f \n',AgeLabels{jj},Table4(jj,1),Table4(jj,2))
        end
        fprintf('Paper: Data 0.786, 0.684, 0.586, 0.457; Model 0.764, 0.611, 0.501, 0.447 \n')

        save ./SavedOutput/Olivetti2006_main.mat Results Table3 Table4 Data
    elseif runc==2
        %% doPart(2): appendix, distance of the three readings' 1970s baselines to the 1970s data
        TableA1=[Results.HC1_exp0.fitdist, Results.HC2_exp0.fitdist, Results.HC3_exp0.fitdist];
        fprintf('\nTable A1: root mean squared log deviation of the 1970s baseline from the 1970s data (16 points) \n')
        fprintf('  reading 1 (footnote 33, eq (*))   reading 2 (eq (*) once per period)   reading 3 (footnote 33, eq (**)) \n')
        fprintf('  %8.4f                          %8.4f                             %8.4f \n',TableA1)

        save ./SavedOutput/Olivetti2006_appendix.mat Results TableA1 Data
    elseif runc==3
        %% doPart(6): earnings in ten-year dollars against the budget as printed, reading 2 baseline
        fprintf('\n=== doPart(6): units of earnings, reading 2 1970s baseline: earningsscale=1 (as printed) vs 50000 (ten-year dollars) === \n')
        es1=Results.HC2_exp0;
        es50000=Results.HC2_exp0_es50000;
        fprintf('  age     hours men: scale 1, 50000 (data)   hours women: scale 1, 50000 (data)   wage men: scale 1, 50000 (data)   wage women: scale 1, 50000 (data) \n')
        for jj=1:N_j
            fprintf('  %s   %7.1f %7.1f (%7.1f)          %7.1f %7.1f (%7.1f)            %6.2f %6.2f (%6.2f)          %6.2f %6.2f (%6.2f) \n',AgeLabels{jj}, ...
                es1.hoursm(jj),es50000.hoursm(jj),Data.hoursm_1970s(jj),es1.hoursf(jj),es50000.hoursf(jj),Data.hoursf_1970s(jj), ...
                es1.wagem(jj),es50000.wagem(jj),Data.wagem_1970s(jj),es1.wagef(jj),es50000.wagef(jj),Data.wagef_1970s(jj))
        end
        fprintf('Root mean squared log deviation from the 1970s data: scale 1 %8.4f, scale 50000 %8.4f \n',es1.fitdist,es50000.fitdist)
        ResultsEarningsScale.HC2_exp0=es1;
        ResultsEarningsScale.HC2_exp0_es50000=es50000;
        save ./SavedOutput/Olivetti2006_earningsscale.mat ResultsEarningsScale Data
    else
        %% doPart(7): grid check, Table 3 and the baseline's distance to the data on the three grids
        fprintf('\n=== doPart(7): grid check, reading 2 === \n')
        fprintf('Grid 1 (doPart(1)): hours steps of 50, human capital 21 x 21; grid 2: hours steps of 50, human capital 11 x 11; \n')
        fprintf('grid 3: hours steps of 25 (husband on [1250,2250]), human capital 11 x 11 \n')
        gridsuffix={'','_grid2','_grid3'};
        Table3grid=zeros(3,2,5); % grid, experiment, age
        for gg=1:3
            base=Results.(['HC2_exp0',gridsuffix{gg}]);
            exp1=Results.(['HC2_exp1',gridsuffix{gg}]);
            exp2=Results.(['HC2_exp2',gridsuffix{gg}]);
            Table3grid(gg,1,:)=100*([exp1.hoursf, mean(exp1.hoursf)]./[base.hoursf, mean(base.hoursf)]-1);
            Table3grid(gg,2,:)=100*([exp2.hoursf, mean(exp2.hoursf)]./[base.hoursf, mean(base.hoursf)]-1);
            fprintf('\nGrid %i: 1970s baseline, root mean squared log deviation from the 1970s data %8.4f \n',gg,base.fitdist)
            fprintf('  age     hours men   hours women   wage men   wage women \n')
            for jj=1:N_j
                fprintf('  %s   %9.1f   %9.1f     %8.2f   %8.2f \n',AgeLabels{jj},base.hoursm(jj),base.hoursf(jj),base.wagem(jj),base.wagef(jj))
            end
            fprintf('Table 3 (percent change in married women''s hours)   20-29    30-39    40-49    50-59    20-59 \n')
            fprintf('  Experiment 1: returns                             %7.1f  %7.1f  %7.1f  %7.1f  %7.1f \n',squeeze(Table3grid(gg,1,:)))
            fprintf('  Experiment 2: gender gap                          %7.1f  %7.1f  %7.1f  %7.1f  %7.1f \n',squeeze(Table3grid(gg,2,:)))
            fprintf('  Share of the data''s 20-59 increase: Experiment 1 %5.1f%%, Experiment 2 %5.1f%% \n', ...
                100*Table3grid(gg,1,5)/(100*(mean(Data.hoursf_1990s)/mean(Data.hoursf_1970s)-1)),100*Table3grid(gg,2,5)/(100*(mean(Data.hoursf_1990s)/mean(Data.hoursf_1970s)-1)))
        end
        ResultsGridCheck=struct();
        for gg=1:3
            for ee=0:2
                fname=['HC2_exp',num2str(ee),gridsuffix{gg}];
                ResultsGridCheck.(fname)=Results.(fname);
            end
        end
        save ./SavedOutput/Olivetti2006_gridcheck.mat ResultsGridCheck Table3grid Data
    end
end

%% doPart(3): figures and LaTeX inputs from the saved results
if doPart(3)==1
    load ./SavedOutput/Olivetti2006_main.mat Results Table3 Table4
    load ./SavedOutput/Olivetti2006_appendix.mat Results TableA1 % Results here also holds doPart(1)'s reading 2 cases

    % Figures in the style of the paper's: Figure 3 plots the model (dashed and dotted, blue) against the 1970s data
    % (solid and crossed, green); Figures 4 and 5 plot the experiment ('1990s', blue) against the model baseline
    % ('1970s', green). Figures A1 and A2 are Figure 3 under readings 1 and 3.
    navy=[0,0,0.5];
    green=[0.2,0.6,0.4];
    for ff=1:5
        if ff==1
            modelres=Results.HC2_exp0;
            compm.hours=Data.hoursm_1970s; compf.hours=Data.hoursf_1970s; compm.wage=Data.wagem_1970s; compf.wage=Data.wagef_1970s;
            legnames={'men\_bench','men\_70s','wom\_bench','wom\_70s'};
            figcaption='Fig. 3. The baseline economy and the data.';
            figname='Figure3';
        elseif ff==2 || ff==3
            if ff==2
                modelres=Results.HC2_exp1;
                figcaption='Fig. 4. Experiment 1 - change in returns to experience.';
                figname='Figure4';
            else
                modelres=Results.HC2_exp2;
                figcaption='Fig. 5. Experiment 2 - change in gender wage gap.';
                figname='Figure5';
            end
            compm.hours=Results.HC2_exp0.hoursm; compf.hours=Results.HC2_exp0.hoursf; compm.wage=Results.HC2_exp0.wagem; compf.wage=Results.HC2_exp0.wagef;
            legnames={'men\_90s','men\_70s','wom\_90s','wom\_70s'};
        else
            if ff==4
                modelres=Results.HC1_exp0;
                figcaption='Fig. A1. The baseline economy and the data, human capital reading 1.';
                figname='FigureA1';
            else
                modelres=Results.HC3_exp0;
                figcaption='Fig. A2. The baseline economy and the data, human capital reading 3.';
                figname='FigureA2';
            end
            compm.hours=Data.hoursm_1970s; compf.hours=Data.hoursf_1970s; compm.wage=Data.wagem_1970s; compf.wage=Data.wagef_1970s;
            legnames={'men\_bench','men\_70s','wom\_bench','wom\_70s'};
        end
        fig=figure('Position',[100,100,640,820]);
        tl=tiledlayout(2,1,'TileSpacing','loose');
        for pp=1:2
            nexttile
            if pp==1
                ym=modelres.hoursm; yc=compm.hours; yf=modelres.hoursf; ycf=compf.hours;
            else
                ym=modelres.wagem; yc=compm.wage; yf=modelres.wagef; ycf=compf.wage;
            end
            plot(1:N_j,ym,'--','Color',navy,'LineWidth',2)
            hold on
            plot(1:N_j,yc,'-','Color',green,'LineWidth',1.5)
            plot(1:N_j,yf,':','Color',navy,'LineWidth',2)
            plot(1:N_j,ycf,'-x','Color',green,'LineWidth',1)
            hold off
            xticks(1:N_j); xticklabels(AgeLabels); xlim([0.6,N_j+0.4])
            ylim([0,1.1*max([ym,yc,yf,ycf])])
            xlabel('age')
            legend(legnames,'Location','northoutside','Orientation','horizontal')
            if pp==1
                ylabel('annual hours')
                title('Panel A: Annual hours worked','FontWeight','normal')
            else
                ylabel('hourly wage')
                title('Panel B: Hourly wages','FontWeight','normal')
            end
        end
        title(tl,figcaption)
        saveas(fig,['./SavedOutput/Graphs/Olivetti2006_',figname,'.png'])
        close(fig)
    end

    % Table 3: percent change in hours worked per married woman
    FID=fopen('./SavedOutput/LatexInputs/Olivetti2006_Table3.tex','w');
    fprintf(FID,'\\begin{tabular}{lccccc} \n \\hline \n');
    fprintf(FID,' & 20--29 & 30--39 & 40--49 & 50--59 & 20--59 \\\\ \n \\hline \n');
    fprintf(FID,'Data & %4.1f & %4.1f & %4.1f & %4.1f & %4.1f \\\\ \n',Table3(1,:));
    fprintf(FID,'Experiment 1: returns & %4.1f & %4.1f & %4.1f & %4.1f & %4.1f \\\\ \n',Table3(2,:));
    fprintf(FID,'Experiment 2: gender gap & %4.1f & %4.1f & %4.1f & %4.1f & %4.1f \\\\ \n',Table3(3,:));
    fprintf(FID,'\\hline \n\\end{tabular} \n');
    fclose(FID);

    % Table 4: gender wage differentials by age
    FID=fopen('./SavedOutput/LatexInputs/Olivetti2006_Table4.tex','w');
    fprintf(FID,'\\begin{tabular}{lcc} \n \\hline \n');
    fprintf(FID,' & Data & Model \\\\ \n \\hline \n');
    for jj=1:N_j
        fprintf(FID,'%s & %5.3f & %5.3f \\\\ \n',strrep(AgeLabels{jj},'-','--'),Table4(jj,1),Table4(jj,2));
    end
    fprintf(FID,'\\hline \n\\end{tabular} \n');
    fclose(FID);

    % Table A1: the three human capital readings, 1970s baseline
    FID=fopen('./SavedOutput/LatexInputs/Olivetti2006_TableA1.tex','w');
    fprintf(FID,'\\begin{tabular}{lccc} \n \\hline \n');
    fprintf(FID,' & Reading 1 & Reading 2 & Reading 3 \\\\ \n \\hline \n');
    fprintf(FID,'RMS log deviation from the 1970s data & %5.3f & %5.3f & %5.3f \\\\ \n',TableA1);
    fprintf(FID,'Men''s hourly wage, 50--59 (data %4.1f) & %5.1f & %5.1f & %5.1f \\\\ \n',Data.wagem_1970s(4),Results.HC1_exp0.wagem(4),Results.HC2_exp0.wagem(4),Results.HC3_exp0.wagem(4));
    fprintf(FID,'Women''s hourly wage, 50--59 (data %4.1f) & %5.2f & %5.2f & %5.2f \\\\ \n',Data.wagef_1970s(4),Results.HC1_exp0.wagef(4),Results.HC2_exp0.wagef(4),Results.HC3_exp0.wagef(4));
    fprintf(FID,'Men''s annual hours, mean over ages (data %4.0f) & %4.0f & %4.0f & %4.0f \\\\ \n',mean(Data.hoursm_1970s),mean(Results.HC1_exp0.hoursm),mean(Results.HC2_exp0.hoursm),mean(Results.HC3_exp0.hoursm));
    fprintf(FID,'Women''s annual hours, mean over ages (data %4.0f) & %4.0f & %4.0f & %4.0f \\\\ \n',mean(Data.hoursf_1970s),mean(Results.HC1_exp0.hoursf),mean(Results.HC2_exp0.hoursf),mean(Results.HC3_exp0.hoursf));
    fprintf(FID,'\\hline \n\\end{tabular} \n');
    fclose(FID);

    % Numbers quoted in the text
    FID=fopen('./SavedOutput/LatexInputs/Olivetti2006_Numbers.tex','w');
    fprintf(FID,'\\newcommand{\\OLshareA}{%3.1f}\n',100*Table3(2,5)/Table3(1,5));
    fprintf(FID,'\\newcommand{\\OLshareB}{%3.1f}\n',100*Table3(3,5)/Table3(1,5));
    fprintf(FID,'\\newcommand{\\OLfitA}{%4.2f}\n',TableA1(1));
    fprintf(FID,'\\newcommand{\\OLfitB}{%4.2f}\n',TableA1(2));
    fprintf(FID,'\\newcommand{\\OLfitC}{%4.2f}\n',TableA1(3));
    fprintf(FID,'\\newcommand{\\OLbasehoursmA}{%4.0f}\n',Results.HC2_exp0.hoursm(1));
    fprintf(FID,'\\newcommand{\\OLbasehoursfA}{%4.0f}\n',Results.HC2_exp0.hoursf(1));
    fprintf(FID,'\\newcommand{\\OLbasehoursfD}{%4.0f}\n',Results.HC2_exp0.hoursf(4));
    fprintf(FID,'\\newcommand{\\OLbasewagemB}{%4.1f}\n',Results.HC2_exp0.wagem(2));
    fprintf(FID,'\\newcommand{\\OLbasewagemD}{%4.1f}\n',Results.HC2_exp0.wagem(4));
    fprintf(FID,'\\newcommand{\\OLbasewagefD}{%4.1f}\n',Results.HC2_exp0.wagef(4));
    fprintf(FID,'\\newcommand{\\OLexpAhoursf}{%3.1f}\n',Table3(2,5));
    fprintf(FID,'\\newcommand{\\OLexpBhoursf}{%3.1f}\n',Table3(3,5));
    fprintf(FID,'\\newcommand{\\OLdatahoursf}{%3.1f}\n',Table3(1,5));
    fprintf(FID,'\\newcommand{\\OLexpAratioD}{%4.3f}\n',Table4(4,2));
    % Human capital growth over ages 20-29 under the three readings at the 1970s data hours (Table 1, 1970s), and the
    % data's wage growth from 20-29 to 30-39
    decfactor=zeros(2,3); % rows men, women; columns readings 1, 2, 3
    for gg=1:2
        if gg==1
            ee=eta_1970s(4:6); hh=Data.hoursm_1970s(1);
        else
            ee=eta_1970s(1:3); hh=Data.hoursf_1970s(1);
        end
        decfactor(gg,:)=[1,0,1];
        for kk=1:10
            etaa=ee(1)+ee(2)*kk+ee(3)*kk^2;
            decfactor(gg,1)=decfactor(gg,1)*((1-Params.delta)+etaa*hh^Params.psi);
            decfactor(gg,3)=decfactor(gg,3)*(1-Params.delta)*exp(etaa*hh^Params.psi);
            if kk==1
                decfactor(gg,2)=(1-Params.delta)+etaa*hh^Params.psi;
            end
        end
    end
    fprintf(FID,'\\newcommand{\\OLdecmA}{%4.2f}\n',decfactor(1,1));
    fprintf(FID,'\\newcommand{\\OLdecmB}{%4.2f}\n',decfactor(1,2));
    fprintf(FID,'\\newcommand{\\OLdecmC}{%4.2f}\n',decfactor(1,3));
    fprintf(FID,'\\newcommand{\\OLdecfA}{%4.2f}\n',decfactor(2,1));
    fprintf(FID,'\\newcommand{\\OLdecfB}{%4.2f}\n',decfactor(2,2));
    fprintf(FID,'\\newcommand{\\OLdecfC}{%4.2f}\n',decfactor(2,3));
    fprintf(FID,'\\newcommand{\\OLdecmData}{%4.2f}\n',Data.wagem_1970s(2)/Data.wagem_1970s(1));
    fprintf(FID,'\\newcommand{\\OLdecfData}{%4.2f}\n',Data.wagef_1970s(2)/Data.wagef_1970s(1));
    % Ages 20-29 have no childcare; without the human capital return to hours the first order conditions give
    % nm^(alpham-1)/nf^(alphaf-1)=pim/pif. Its value at the 1970s data hours:
    fprintf(FID,'\\newcommand{\\OLfocratioData}{%4.2f}\n',(Data.hoursm_1970s(1)/Params.hoursscale)^(Params.alpham-1)/(Data.hoursf_1970s(1)/Params.hoursscale)^(Params.alphaf-1));
    fprintf(FID,'\\newcommand{\\OLfocratioPi}{%4.2f}\n',pi_1970s(2)/pi_1970s(1));
    fclose(FID);

    % doPart(8)'s recalibration: parameters, the recalibrated baseline against the data, and Table 3 from it
    load ./SavedOutput/Olivetti2006_recalib.mat ResultsRecalib Table3recalib calibtime
    rp=ResultsRecalib.exp0.Params;
    FID=fopen('./SavedOutput/LatexInputs/Olivetti2006_TableRecalibParams.tex','w');
    fprintf(FID,'\\begin{tabular}{lccccccc} \n \\hline \n');
    fprintf(FID,' & $\\alpha_m$ & $\\alpha_f$ & $A$ & $b$ & $\\rho$ & $\\gamma_2$ & $\\gamma_3$ \\\\ \n \\hline \n');
    fprintf(FID,'Table 2 (initial guess) & %5.2f & %5.2f & %5.2f & %5.2f & %5.2f & %5.2f & %5.2f \\\\ \n',Params.alpham,Params.alphaf,Params.A,Params.b,Params.rho,Params.gammaj(2),Params.gammaj(3));
    fprintf(FID,'Recalibrated & %5.2f & %5.2f & %5.2f & %5.2f & %5.2f & %5.2f & %5.2f \\\\ \n',rp.alpham,rp.alphaf,rp.A,rp.b,rp.rho,rp.gammaj(2),rp.gammaj(3));
    fprintf(FID,'\\hline \n\\end{tabular} \n');
    fclose(FID);
    FID=fopen('./SavedOutput/LatexInputs/Olivetti2006_TableRecalibFit.tex','w');
    fprintf(FID,'\\begin{tabular}{lcccc} \n \\hline \n');
    fprintf(FID,' & Hours, men & Hours, women & Wage, men & Wage, women \\\\ \n \\hline \n');
    for jj=1:N_j
        fprintf(FID,'%s & %4.0f (%4.0f) & %4.0f (%4.0f) & %5.2f (%5.2f) & %5.2f (%5.2f) \\\\ \n',strrep(AgeLabels{jj},'-','--'), ...
            ResultsRecalib.exp0.hoursm(jj),Data.hoursm_1970s(jj),ResultsRecalib.exp0.hoursf(jj),Data.hoursf_1970s(jj), ...
            ResultsRecalib.exp0.wagem(jj),Data.wagem_1970s(jj),ResultsRecalib.exp0.wagef(jj),Data.wagef_1970s(jj));
    end
    fprintf(FID,'\\hline \n\\end{tabular} \n');
    fclose(FID);
    FID=fopen('./SavedOutput/LatexInputs/Olivetti2006_TableRecalibTable3.tex','w');
    fprintf(FID,'\\begin{tabular}{lccccc} \n \\hline \n');
    fprintf(FID,' & 20--29 & 30--39 & 40--49 & 50--59 & 20--59 \\\\ \n \\hline \n');
    fprintf(FID,'Data & %4.1f & %4.1f & %4.1f & %4.1f & %4.1f \\\\ \n',Table3recalib(1,:));
    fprintf(FID,'Experiment 1: returns & %4.1f & %4.1f & %4.1f & %4.1f & %4.1f \\\\ \n',Table3recalib(2,:));
    fprintf(FID,'Experiment 2: gender gap & %4.1f & %4.1f & %4.1f & %4.1f & %4.1f \\\\ \n',Table3recalib(3,:));
    fprintf(FID,'\\hline \n\\end{tabular} \n');
    fclose(FID);
    FID=fopen('./SavedOutput/LatexInputs/Olivetti2006_NumbersRecalib.tex','w');
    fprintf(FID,'\\newcommand{\\OLrecalfit}{%5.3f}\n',ResultsRecalib.exp0.fitdist);
    fprintf(FID,'\\newcommand{\\OLrecalshareA}{%3.1f}\n',100*Table3recalib(2,5)/Table3recalib(1,5));
    fprintf(FID,'\\newcommand{\\OLrecalshareB}{%3.1f}\n',100*Table3recalib(3,5)/Table3recalib(1,5));
    fprintf(FID,'\\newcommand{\\OLrecaltime}{%3.0f}\n',calibtime/60);
    fclose(FID);

    % doPart(9)'s human capital reading 4 (the estimated law with its estimated intercept, our own PSID estimates):
    % the intercepts, the implied yearly depreciation at zero hours, the decade factors at the 1970s data hours, and
    % the corner solutions of the 1970s baseline and Experiment 1 (Table 3 is not reported: the solutions sit on the
    % grid edges)
    load ./SavedOutput/Olivetti2006_reading4.mat ResultsR4 own_eta_1970s own_chat_1970s own_chat_1990s
    decfacR4=ones(2,3); % rows women, men; columns periods 1-3
    for gg=1:2
        if gg==1
            e=own_eta_1970s(1:3); chatg=own_chat_1970s(1); hrs=Data.hoursf_1970s;
        else
            e=own_eta_1970s(4:6); chatg=own_chat_1970s(2); hrs=Data.hoursm_1970s;
        end
        for jj=1:3
            for kk=0:9
                ay=1+10*(jj-1)+kk;
                decfacR4(gg,jj)=decfacR4(gg,jj)*exp(chatg+(e(1)+e(2)*ay+e(3)*ay^2)*hrs(jj)^Params.psi);
            end
        end
    end
    FID=fopen('./SavedOutput/LatexInputs/Olivetti2006_NumbersReading4.tex','w');
    fprintf(FID,'\\newcommand{\\OLrfourcf}{%5.3f}\n',own_chat_1970s(1));
    fprintf(FID,'\\newcommand{\\OLrfourcm}{%5.3f}\n',own_chat_1970s(2));
    fprintf(FID,'\\newcommand{\\OLrfourcfnineties}{%5.3f}\n',own_chat_1990s(1));
    fprintf(FID,'\\newcommand{\\OLrfourcmnineties}{%5.3f}\n',own_chat_1990s(2));
    fprintf(FID,'\\newcommand{\\OLrfourdeltaf}{%2.0f}\n',100*(1-exp(own_chat_1970s(1))));
    fprintf(FID,'\\newcommand{\\OLrfourdeltam}{%2.0f}\n',100*(1-exp(own_chat_1970s(2))));
    fprintf(FID,'\\newcommand{\\OLrfourdecfA}{%4.2f}\n',decfacR4(1,1));
    fprintf(FID,'\\newcommand{\\OLrfourdecfB}{%4.2f}\n',decfacR4(1,2));
    fprintf(FID,'\\newcommand{\\OLrfourdecfC}{%4.2f}\n',decfacR4(1,3));
    fprintf(FID,'\\newcommand{\\OLrfourdecmA}{%4.2f}\n',decfacR4(2,1));
    fprintf(FID,'\\newcommand{\\OLrfourdecmB}{%4.2f}\n',decfacR4(2,2));
    fprintf(FID,'\\newcommand{\\OLrfourdecmC}{%4.2f}\n',decfacR4(2,3));
    % yearly growth of women's human capital at age 20 at the 1970s data hours of women and of men (log points)
    fprintf(FID,'\\newcommand{\\OLrfourgrowthlow}{%.0f}\n',100*(own_chat_1970s(1)+(own_eta_1970s(1)+own_eta_1970s(2)+own_eta_1970s(3))*Data.hoursf_1970s(1)^Params.psi));
    fprintf(FID,'\\newcommand{\\OLrfourgrowthhigh}{%.0f}\n',100*(own_chat_1970s(1)+(own_eta_1970s(1)+own_eta_1970s(2)+own_eta_1970s(3))*Data.hoursm_1970s(1)^Params.psi));
    fprintf(FID,'\\newcommand{\\OLrfourbasehoursfA}{%.0f}\n',ResultsR4.exp0.hoursf(1));
    fprintf(FID,'\\newcommand{\\OLrfourbasehoursm}{%.0f}\n',ResultsR4.exp0.hoursm(1));
    fprintf(FID,'\\newcommand{\\OLrfourbasewagefD}{%4.2f}\n',ResultsR4.exp0.wagef(4));
    fprintf(FID,'\\newcommand{\\OLrfourbasewagemD}{%.0f}\n',ResultsR4.exp0.wagem(4));
    fprintf(FID,'\\newcommand{\\OLrfourexpAhoursfB}{%.0f}\n',ResultsR4.exp1.hoursf(2));
    fprintf(FID,'\\newcommand{\\OLrfourexpAhoursm}{%.0f}\n',ResultsR4.exp1.hoursm(2));
    fclose(FID);
end

%% doPart(4): Census data, Figures 1 and 2
% Weekly hours worked per person (zero for those not at work), by age group, in the 1970 and 1990 Census (the paper
% uses the Census tabulations of McGrattan and Rogerson, 1998). Groups: married women and married men (married, spouse
% present), married mothers (married women with an own child under 5 in the household, 'children of preschool age'),
% single women (never married). Samples: the 1970 1% Form 1 state sample and the 1990 1% sample, person weights.
% Hours are 'hours worked last week': exact in 1990 (HRSWORK1); 1970 only has them in intervals (HRSWORK2), and each
% 1970 interval is given the person-weighted mean of the 1990 exact hours of those whose hours fall in that interval.
if doPart(4)==1
    if censusdataload>=1
        if censusdataload==2
            % Paste your own IPUMS API key here (a free key from https://account.ipums.org/api_keys, after registering
            % for IPUMS USA); delete it again before sharing the code. Or set the environment variable IPUMS_API_KEY.
            ipums_api_key='';
            if isempty(ipums_api_key)
                ipums_api_key=getenv('IPUMS_API_KEY');
            end
            if isempty(ipums_api_key)
                error('Olivetti2006: censusdataload=2 pulls the Census from IPUMS and needs an IPUMS API key: put it on the line ipums_api_key=''''; in doPart(4), or set the environment variable IPUMS_API_KEY. Or set censusdataload=0 to use the saved profiles.')
            end
            if ~exist('./Data/Census','dir'); mkdir('./Data/Census'); end
            CensusData=getIPUMSdata(ipums_api_key,'census',{'YEAR','SEX','AGE','MARST','NCHLT5','HRSWORK1','HRSWORK2','PERWT'},1970,1990,{'us1970a','us1990b'},1,'./Data/Census','Olivetti2006_Census',struct('datatype','rawdata'));
        else
            CensusData=ImportCPSdata('./Data/Census/Olivetti2006_Census',struct('datatype','rawdata'));
        end

        year=CensusData.YEAR.value;
        sex=CensusData.SEX.value; % 1 male, 2 female
        age=CensusData.AGE.value;
        marst=CensusData.MARST.value; % 1 married spouse present, 6 never married
        nchlt5=CensusData.NCHLT5.value;
        perwt=CensusData.PERWT.value;
        hrswork1=CensusData.HRSWORK1.value; % exact hours last week, 1990 (0 = N/A)
        hrswork2=CensusData.HRSWORK2.value; % intervalled hours last week (0 = N/A)
        clear CensusData

        % Hours in each HRSWORK2 interval: the 1990 mean exact hours within the interval
        intervalhours=zeros(1,8);
        for ii=1:8
            sel=(year==1990) & (hrswork2==ii) & (hrswork1>0);
            intervalhours(ii)=sum(hrswork1(sel).*perwt(sel))/sum(perwt(sel));
        end
        fprintf('\nCensus: hours given to the 1970 intervals of hours worked last week (1990 mean exact hours in each interval) \n')
        intervalnames={'1-14','15-29','30-34','35-39','40','41-48','49-59','60+'};
        for ii=1:8
            fprintf('  %6s hours: %6.2f \n',intervalnames{ii},intervalhours(ii))
        end
        hours=zeros(size(year));
        hours(year==1990)=hrswork1(year==1990);
        for ii=1:8
            hours(year==1970 & hrswork2==ii)=intervalhours(ii);
        end

        % Profiles: rows age groups, columns 1970 and 1990
        Census.agegroups=[15,24; 25,34; 35,44; 45,54; 55,64];
        Census.agelabels={'15-24','25-34','35-44','45-54','55-64'};
        Census.groupnames={'married mothers','married women','single women','married men'};
        groupsel={(sex==2)&(marst==1)&(nchlt5>=1), (sex==2)&(marst==1), (sex==2)&(marst==6), (sex==1)&(marst==1)};
        Census.hours=zeros(size(Census.agegroups,1),2,4); % age group, year, group
        Census.N=zeros(size(Census.agegroups,1),2,4); % unweighted counts
        censusyears=[1970,1990];
        for gg=1:4
            for yy=1:2
                for aa=1:size(Census.agegroups,1)
                    sel=groupsel{gg} & (year==censusyears(yy)) & (age>=Census.agegroups(aa,1)) & (age<=Census.agegroups(aa,2));
                    Census.hours(aa,yy,gg)=sum(hours(sel).*perwt(sel))/sum(perwt(sel));
                    Census.N(aa,yy,gg)=sum(sel);
                end
            end
        end
        Census.intervalhours=intervalhours;
        clear year sex age marst nchlt5 perwt hrswork1 hrswork2 hours groupsel
        save ./SavedOutput/Olivetti2006_Census.mat Census
    else
        load ./SavedOutput/Olivetti2006_Census.mat Census
    end

    fprintf('\nCensus: weekly hours worked per person, by age group (person weights) \n')
    for gg=1:4
        fprintf('  %s \n',Census.groupnames{gg})
        fprintf('    age       1970     1990     (N 1970, N 1990) \n')
        for aa=1:size(Census.agegroups,1)
            fprintf('    %s   %6.2f   %6.2f     (%i, %i) \n',Census.agelabels{aa},Census.hours(aa,1,gg),Census.hours(aa,2,gg),Census.N(aa,1,gg),Census.N(aa,2,gg))
        end
    end

    navy=[0,0,0.5];
    green=[0.2,0.6,0.4];
    darkgreen=[0,0.35,0];

    % Figure 1: married women, 1970 and 1990, ages 15-64
    fig=figure('Position',[100,100,700,450]);
    plot(1:5,Census.hours(:,1,2),'-*','Color',darkgreen,'LineWidth',1)
    hold on
    plot(1:5,Census.hours(:,2,2),'--x','Color',navy,'LineWidth',1)
    hold off
    xticks(1:5); xticklabels(Census.agelabels); xlim([0.6,5.4]); ylim([5,30])
    xlabel('Age group'); ylabel('average hours per person')
    legend('1970','1990','Location','northoutside','Orientation','horizontal')
    title('Fig. 1. Weekly average hours worked per married woman.','FontWeight','normal')
    saveas(fig,'./SavedOutput/Graphs/Olivetti2006_Figure1.png')
    close(fig)

    % Figure 2: the four groups, ages 15-54, Panel A 1970 and Panel B 1990
    fig=figure('Position',[100,100,640,820]);
    tl=tiledlayout(2,1,'TileSpacing','loose');
    panelnames={'Panel A: Census 1970','Panel B: Census 1990'};
    for yy=1:2
        nexttile
        plot(1:4,Census.hours(1:4,yy,1),':','Color',navy,'LineWidth',2)
        hold on
        plot(1:4,Census.hours(1:4,yy,2),'--','Color',darkgreen,'LineWidth',2)
        plot(1:4,Census.hours(1:4,yy,3),'-','Color',navy,'LineWidth',1.5)
        plot(1:4,Census.hours(1:4,yy,4),'-*','Color',green,'LineWidth',1)
        hold off
        xticks(1:4); xticklabels(Census.agelabels(1:4)); xlim([0.6,4.4]); ylim([3,43])
        xlabel('age group'); ylabel('hours')
        legend(Census.groupnames,'Location','northoutside','Orientation','horizontal')
        title(panelnames{yy},'FontWeight','normal')
    end
    title(tl,'Fig. 2. Weekly average hours worked per person.')
    saveas(fig,'./SavedOutput/Graphs/Olivetti2006_Figure2.png')
    close(fig)
end

%% doPart(5): PSID data, Tables A.2, A.1 and 1
% Waves 1970-1977 and 1990-1997 (extract J367933, variables in HandInputs/Olivetti2006_PSIDDataRequest.txt). Wages are
% in 1992 dollars using the CPI-U annual averages in HandInputs/Olivetti2006_CPIU.csv (BLS, 1982-84=100). Choices the
% paper does not state: the SRC cross-section sample only (each wave then has roughly the 2000 men and women aged 20-60
% that Appendix A mentions), marital status from the PSID's generated variable (cohabitors counted as married), and for
% Table 1 full-time work (1500+ hours) in both years of a pair.
% The PSID output goes to its own diary.
if doPart(5)==1
    diary off
    psiddiary=['./Olivetti2006_PSID_Diary_',psiddatatype,'.txt'];
    if exist(psiddiary,'file'), delete(psiddiary); end
    diary(psiddiary)

    CPI=readmatrix('./HandInputs/Olivetti2006_CPIU.csv');
    PSIDTables=Olivetti2006_PSIDDataWork('./Data/PSID/J367933',['./Data/Olivetti2006_PSIDimported_',psiddatatype,'.mat'],psiddataload,psiddatatype,CPI,1,1500,0.2,0.4);
    save(['./SavedOutput/Olivetti2006_PSIDTables_',psiddatatype,'.mat'],'PSIDTables')

    % LaTeX tables (our numbers only; the originals are shown above them in the write-up)
    T=PSIDTables.TableA2;
    FID=fopen(['./SavedOutput/LatexInputs/Olivetti2006_TableA2psid_',psiddatatype,'.tex'],'w');
    fprintf(FID,'\\begin{tabular}{lcccccccc} \n \\hline \n');
    fprintf(FID,' & \\multicolumn{4}{c}{Annual hours} & \\multicolumn{4}{c}{Hourly wage} \\\\ \n');
    fprintf(FID,' & \\multicolumn{2}{c}{1970s} & \\multicolumn{2}{c}{1990s} & \\multicolumn{2}{c}{1970s} & \\multicolumn{2}{c}{1990s} \\\\ \n');
    fprintf(FID,'Age & men & women & men & women & men & women & men & women \\\\ \n \\hline \n');
    agelabels={'20--29','30--39','40--49','50--59'};
    for aa=1:4
        fprintf(FID,'%s & %6.1f & %6.1f & %6.1f & %6.1f & %4.1f & %4.1f & %4.1f & %4.1f \\\\ \n',agelabels{aa}, ...
            T.hoursm(aa,1),T.hoursf(aa,1),T.hoursm(aa,2),T.hoursf(aa,2),T.wagem(aa,1),T.wagef(aa,1),T.wagem(aa,2),T.wagef(aa,2));
    end
    fprintf(FID,'\\hline \n\\end{tabular} \n');
    fclose(FID);

    T=PSIDTables.TableA1;
    FID=fopen(['./SavedOutput/LatexInputs/Olivetti2006_TableA1psid_',psiddatatype,'.tex'],'w');
    fprintf(FID,'\\begin{tabular}{lcccccccc} \n \\hline \n');
    fprintf(FID,' & \\multicolumn{4}{c}{1970s} & \\multicolumn{4}{c}{1990s} \\\\ \n');
    fprintf(FID,' & \\multicolumn{2}{c}{working} & \\multicolumn{2}{c}{non-working} & \\multicolumn{2}{c}{working} & \\multicolumn{2}{c}{non-working} \\\\ \n');
    fprintf(FID,' & women & men & women & men & women & men & women & men \\\\ \n \\hline \n');
    for ss=1:numel(PSIDTables.TableA1statnames)
        fprintf(FID,'%s',strrep(PSIDTables.TableA1statnames{ss},'<','$<$'));
        for cc=1:8
            if isnan(T.mean(ss,cc))
                fprintf(FID,' & ');
            else
                fprintf(FID,' & %5.2f',T.mean(ss,cc));
            end
        end
        fprintf(FID,' \\\\ \n');
        for cc=1:8
            if isnan(T.sd(ss,cc))
                fprintf(FID,' & ');
            else
                fprintf(FID,' & (%5.2f)',T.sd(ss,cc));
            end
        end
        fprintf(FID,' \\\\ \n');
    end
    fprintf(FID,'N of observations'); fprintf(FID,' & %i',T.N); fprintf(FID,' \\\\ \n');
    fprintf(FID,'\\hline \n\\end{tabular} \n');
    fclose(FID);

    T=PSIDTables.Table1;
    FID=fopen(['./SavedOutput/LatexInputs/Olivetti2006_Table1psid_',psiddatatype,'.tex'],'w');
    fprintf(FID,'\\begin{tabular}{lcccc} \n \\hline \n');
    fprintf(FID,' & \\multicolumn{2}{c}{1970s} & \\multicolumn{2}{c}{1990s} \\\\ \n');
    fprintf(FID,' & women & men & women & men \\\\ \n \\hline \n');
    rownames={'$\eta_0$','$\eta_1$','$\eta_2$','constant'}; % printed with %s, so single backslashes
    for rr=1:4
        fprintf(FID,'%s',rownames{rr}); fprintf(FID,' & %10.3g',T.eta(rr,:)); fprintf(FID,' \\\\ \n');
        fprintf(FID,' '); fprintf(FID,' & (%9.2g)',T.se(rr,:)); fprintf(FID,' \\\\ \n');
    end
    fprintf(FID,'$\\rho$'); fprintf(FID,' & %5.2f',T.rho); fprintf(FID,' \\\\ \n');
    fprintf(FID,'Observations'); fprintf(FID,' & %i',T.N); fprintf(FID,' \\\\ \n');
    fprintf(FID,'\\hline \n\\end{tabular} \n');
    fclose(FID);

    diary off
    diary ./Olivetti2006_Diary.txt % back to the main diary (diary appends)
end

%% doPart(8): recalibration of the reading 2 baseline, following the paper's Section 5
% Section 5 fixes the human capital production function at its Table 1 1970s values, r and beta, the rental rates pi_g
% (so that age 20-29 wages equal the data) and the initial conditions, and chooses the remaining 'seven free parameters'
% (Section 6.1) to match the 1970s hours and hourly wage age profiles of married men and women (Table A.2), '14 data
% points': hours at the four ages and wages at ages 30-59 (age 20-29 wages are pinned by pi_g), for men and women. The
% seven are alpham, alphaf, A, b, rho and the childcare weights gamma_2, gamma_3. The paper does not say how the
% distance was measured; we use the sum of squared log deviations (percentage deviations, so hours and wages count
% alike), which is our choice. Solved on gridconfig 2 (human capital 11 x 11; doPart(7) shows the results are the same
% as on the main grids, and each solution is about three times faster). Then Experiments 1 and 2 are rerun from the
% recalibrated baseline. -> SavedOutput/Olivetti2006_recalib.mat
if doPart(8)==1
    fprintf('\n=== doPart(8): recalibration of the reading 2 baseline to the 1970s profiles (paper Section 5) === \n')

    % The baseline as in doPart(1): reading 2, 1970s human capital parameters and rental rates, budget as printed
    Params.HCreading=2;
    Params.earningsscale=1;
    Params.eta0f=eta_1970s(1); Params.eta1f=eta_1970s(2); Params.eta2f=eta_1970s(3);
    Params.eta0m=eta_1970s(4); Params.eta1m=eta_1970s(5); Params.eta2m=eta_1970s(6);
    Params.pif=pi_1970s(1); Params.pim=pi_1970s(2);
    % Initial guess: Table 2
    Params.alpham=3.02;
    Params.alphaf=2.88;
    Params.A=25;
    Params.b=0.35;
    Params.rho=0.75;
    Params.gammaj=[0,0.56,0.23,0];

    % Grids: gridconfig 2 with the reading 2 ranges (as in the run loop above)
    n_nf=51; n_nm=36; n_hf=11; n_hm=11;
    nf_grid=linspace(0,0.5,n_nf)';
    nm_grid=linspace(0.25,0.6,n_nm)';
    n_d=[n_nf,n_nm];
    n_a=[n_assets,n_hf,n_hm];
    d_grid=[nf_grid; nm_grid];
    simoptions.d_grid=d_grid;
    assets_lb=-10; assets_ub=15;
    hf_lb=0.3; hf_ub=3;
    hm_lb=0.5; hm_ub=4;
    n_assetsneg=round((n_assets-1)*(-assets_lb)/(assets_ub-assets_lb))+1;
    assets_grid=[linspace(assets_lb,0,n_assetsneg)'; linspace(0,assets_ub,n_assets-n_assetsneg+1)'];
    assets_grid(n_assetsneg+1)=[];
    n_hfbelow=round((n_hf-1)*(-log(hf_lb))/(log(hf_ub)-log(hf_lb)))+1;
    hf_grid=[exp(linspace(log(hf_lb),0,n_hfbelow))'; exp(linspace(0,log(hf_ub),n_hf-n_hfbelow+1))'];
    hf_grid(n_hfbelow+1)=[];
    n_hmbelow=round((n_hm-1)*(-log(hm_lb))/(log(hm_ub)-log(hm_lb)))+1;
    hm_grid=[exp(linspace(log(hm_lb),0,n_hmbelow))'; exp(linspace(0,log(hm_ub),n_hm-n_hmbelow+1))'];
    hm_grid(n_hmbelow+1)=[];
    a_grid=[assets_grid; hf_grid; hm_grid];
    simoptions.a_grid=a_grid;
    jequaloneDist=zeros([n_a,1],'gpuArray');
    jequaloneDist(n_assetsneg,n_hfbelow,n_hmbelow)=1; % age 20: no assets, h=1 for both

    % Targets: Table A.2 1970s, 14 points (NaN omits the age 20-29 wages)
    TargetMoments.AgeConditionalStats.hoursm.Mean=Data.hoursm_1970s;
    TargetMoments.AgeConditionalStats.hoursf.Mean=Data.hoursf_1970s;
    TargetMoments.AgeConditionalStats.wagem.Mean=[NaN, Data.wagem_1970s(2:4)];
    TargetMoments.AgeConditionalStats.wagef.Mean=[NaN, Data.wagef_1970s(2:4)];

    CalibParamNames={'alpham','alphaf','A','b','rho','gammaj'};
    caliboptions=struct();
    caliboptions.metric='sum_logratiosquared';
    caliboptions.omitcalibparam.gammaj=[0,NaN,NaN,0]; % only gamma_2 and gamma_3 (no childcare in periods 1 and 4)
    caliboptions.constrainAtoB={'alpham','alphaf','rho'};
    caliboptions.constrainAtoBlimits.alpham=[1.2,10]; % labour supply elasticity 1/(alpha-1) between 0.11 and 5
    caliboptions.constrainAtoBlimits.alphaf=[1.2,10];
    caliboptions.constrainAtoBlimits.rho=[-3,0.95]; % CES childcare, rho<1
    caliboptions.constrainpositive={'A','b'};
    caliboptions.constrain0to1={'gammaj'};
    % Hours are chosen on a grid (steps of 50 hours, 10 with the interpolation layer), so the model moments are step
    % functions of the parameters: lsqnonlin's finite differences need steps large enough to move hours across grid
    % points (0.05 is about a 3-5% change in each parameter at the initial guess)
    caliboptions.finitedifferencestepsize=0.05;
    caliboptions.toleranceparams=10^(-3);
    caliboptions.toleranceobjective=10^(-5);
    vfoptions_calib=vfoptions;
    vfoptions_calib.verbose=0;

    tic;
    [CalibParams,calibsummary]=CalibrateLifeCycleModel(CalibParamNames,TargetMoments,n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,jequaloneDist,AgeWeightParamNames,[],FnsToEvaluate,caliboptions,vfoptions_calib,simoptions);
    calibtime=toc;
    fprintf('Calibration took %8.1f minutes \n',calibtime/60)

    for pp=1:numel(CalibParamNames)
        Params.(CalibParamNames{pp})=CalibParams.(CalibParamNames{pp});
    end
    Params.gammaj=reshape(Params.gammaj,1,N_j);
    fprintf('Recalibrated parameters (Table 2 in brackets): \n')
    fprintf('  alpham %8.4f (3.02), alphaf %8.4f (2.88), A %8.4f (25), b %8.4f (0.35), rho %8.4f (0.75), gamma_2 %8.4f (0.56), gamma_3 %8.4f (0.23) \n', ...
        Params.alpham,Params.alphaf,Params.A,Params.b,Params.rho,Params.gammaj(2),Params.gammaj(3))
    fprintf('Calibration objective %10.6f \n',calibsummary.objvalue)

    % Baseline and both experiments at the recalibrated parameters
    ResultsRecalib=struct();
    for ee=0:2
        if ee==1
            etavec=eta_1990s;
        else
            etavec=eta_1970s;
        end
        Params.eta0f=etavec(1); Params.eta1f=etavec(2); Params.eta2f=etavec(3);
        Params.eta0m=etavec(4); Params.eta1m=etavec(5); Params.eta2m=etavec(6);
        if ee==2
            Params.pif=pi_1990s(1); Params.pim=pi_1990s(2);
        else
            Params.pif=pi_1970s(1); Params.pim=pi_1970s(2);
        end
        [V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions_calib);
        StationaryDist=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy,n_d,n_a,n_z,N_j,pi_z,Params,simoptions);
        AgeConditionalStats=LifeCycleProfiles_FHorz_Case1(StationaryDist,Policy,FnsToEvaluate,Params,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,simoptions);
        casename=['exp',num2str(ee)];
        ResultsRecalib.(casename).hoursf=gather(AgeConditionalStats.hoursf.Mean);
        ResultsRecalib.(casename).hoursm=gather(AgeConditionalStats.hoursm.Mean);
        ResultsRecalib.(casename).wagef=gather(AgeConditionalStats.wagef.Mean);
        ResultsRecalib.(casename).wagem=gather(AgeConditionalStats.wagem.Mean);
        ResultsRecalib.(casename).nf=gather(AgeConditionalStats.nf.Mean);
        ResultsRecalib.(casename).nm=gather(AgeConditionalStats.nm.Mean);
        ResultsRecalib.(casename).aprime=gather(AgeConditionalStats.aprime.Mean);
        ResultsRecalib.(casename).hf=gather(AgeConditionalStats.hf.Mean);
        ResultsRecalib.(casename).hm=gather(AgeConditionalStats.hm.Mean);
        ResultsRecalib.(casename).Params=Params;
        fprintf('\nRecalibrated, experiment %i (0=1970s baseline, 1=1990s returns, 2=1990s gender gap) \n',ee)
        fprintf('  age     hours men   hours women   wage men   wage women   [nf in [%5.3f,%5.3f], nm in [%5.3f,%5.3f], aprime in [%6.1f,%6.1f]] \n', ...
            nf_grid(1),nf_grid(end),nm_grid(1),nm_grid(end),assets_grid(1),assets_grid(end))
        for jj=1:N_j
            fprintf('  %s   %9.1f   %9.1f     %8.2f   %8.2f      nf %6.4f, nm %6.4f, aprime %8.3f \n',AgeLabels{jj}, ...
                ResultsRecalib.(casename).hoursm(jj),ResultsRecalib.(casename).hoursf(jj),ResultsRecalib.(casename).wagem(jj),ResultsRecalib.(casename).wagef(jj), ...
                ResultsRecalib.(casename).nf(jj),ResultsRecalib.(casename).nm(jj),ResultsRecalib.(casename).aprime(jj))
        end
        clear V Policy StationaryDist
    end

    % Fit of the recalibrated baseline: same 16-point distance as doParts 1, 2, 6 and 7
    base=ResultsRecalib.exp0;
    logdev=[log(base.hoursm./Data.hoursm_1970s), log(base.hoursf./Data.hoursf_1970s), log(base.wagem./Data.wagem_1970s), log(base.wagef./Data.wagef_1970s)];
    ResultsRecalib.exp0.fitdist=sqrt(mean(logdev.^2));
    fprintf('\nRecalibrated 1970s baseline: root mean squared log deviation from the 1970s data = %8.4f (Table 2 parameters, same grid: 0.2800) \n',ResultsRecalib.exp0.fitdist)
    fprintf('  age     hours men (data)    hours women (data)   wage men (data)   wage women (data) \n')
    for jj=1:N_j
        fprintf('  %s   %7.1f (%7.1f)   %7.1f (%7.1f)    %6.2f (%6.2f)    %6.2f (%6.2f) \n',AgeLabels{jj}, ...
            base.hoursm(jj),Data.hoursm_1970s(jj),base.hoursf(jj),Data.hoursf_1970s(jj),base.wagem(jj),Data.wagem_1970s(jj),base.wagef(jj),Data.wagef_1970s(jj))
    end

    % Table 3 from the recalibrated baseline
    exp1=ResultsRecalib.exp1;
    exp2=ResultsRecalib.exp2;
    Table3recalib=zeros(3,5);
    Table3recalib(1,:)=100*([Data.hoursf_1990s, mean(Data.hoursf_1990s)]./[Data.hoursf_1970s, mean(Data.hoursf_1970s)]-1);
    Table3recalib(2,:)=100*([exp1.hoursf, mean(exp1.hoursf)]./[base.hoursf, mean(base.hoursf)]-1);
    Table3recalib(3,:)=100*([exp2.hoursf, mean(exp2.hoursf)]./[base.hoursf, mean(base.hoursf)]-1);
    fprintf('\nTable 3 from the recalibrated baseline: change in hours worked per married woman (percent) \n')
    fprintf('                          20-29    30-39    40-49    50-59    20-59 \n')
    fprintf('Data (Table A.2)        %7.1f  %7.1f  %7.1f  %7.1f  %7.1f \n',Table3recalib(1,:))
    fprintf('Experiment 1: returns   %7.1f  %7.1f  %7.1f  %7.1f  %7.1f \n',Table3recalib(2,:))
    fprintf('Experiment 2: gender gap%7.1f  %7.1f  %7.1f  %7.1f  %7.1f \n',Table3recalib(3,:))
    fprintf('Share of the data''s 20-59 increase accounted for: Experiment 1 %5.1f%%, Experiment 2 %5.1f%% (paper: 96%%, 18%%; Table 2 parameters: 4.7%%, 6.7%% on this grid) \n', ...
        100*Table3recalib(2,5)/Table3recalib(1,5),100*Table3recalib(3,5)/Table3recalib(1,5))

    save ./SavedOutput/Olivetti2006_recalib.mat ResultsRecalib Table3recalib CalibParams calibsummary calibtime Data
end

%% doPart(9): human capital reading 4, the law of motion as estimated, with our own PSID estimates
% Reading 4 (Olivetti2006_aprimeFn) iterates the estimated yearly equation over the decade with the intercept the
% regression itself estimates, chat, in place of the imposed ln(1-delta), which the regression does not identify. The
% intercept is only available from our own regression, so this part uses our own Table 1 estimates (eta and chat, from
% doPart(5), SavedOutput/Olivetti2006_PSIDTables_<psiddatatype>.mat); everything else is as in doPart(1) (Table 2
% preferences, the paper's rental rates and Table A.2 data). Runs: the 1970s baseline; Experiment 1 as in the paper
% (1990s eta, 1970s intercept); Experiment 1 with the whole 1990s law (eta and intercept); Experiment 2 (1990s rental
% rates). -> SavedOutput/Olivetti2006_reading4.mat
if doPart(9)==1
    fprintf('\n=== doPart(9): human capital reading 4 (the estimated law, our own PSID estimates) === \n')
    load(['./SavedOutput/Olivetti2006_PSIDTables_',psiddatatype,'.mat'],'PSIDTables')
    T1=PSIDTables.Table1; % columns 1970s women, 1970s men, 1990s women, 1990s men; rows eta0, eta1, eta2, constant
    own_eta_1970s=[T1.eta(1:3,1)', T1.eta(1:3,2)']; % [eta0f,eta1f,eta2f,eta0m,eta1m,eta2m]
    own_eta_1990s=[T1.eta(1:3,3)', T1.eta(1:3,4)'];
    own_chat_1970s=[T1.chat(1), T1.chat(2)]; % [chatf,chatm]
    own_chat_1990s=[T1.chat(3), T1.chat(4)];
    fprintf('Our Table 1 (%s): eta0f, eta1f, eta2f, eta0m, eta1m, eta2m; chatf, chatm \n',PSIDTables.datatype)
    fprintf('  1970s: %10.3e %10.3e %10.3e %10.3e %10.3e %10.3e; %8.4f %8.4f \n',own_eta_1970s,own_chat_1970s)
    fprintf('  1990s: %10.3e %10.3e %10.3e %10.3e %10.3e %10.3e; %8.4f %8.4f \n',own_eta_1990s,own_chat_1990s)

    Params.HCreading=4;
    Params.earningsscale=1;
    Params.alpham=3.02; Params.alphaf=2.88; Params.A=25; Params.b=0.35; Params.rho=0.75; Params.gammaj=[0,0.56,0.23,0]; % Table 2

    % Decade factor of human capital, h_{j+1}/h_j, at the 1970s data hours, under reading 4 (as in Section 5 of the write-up)
    for gg=1:2
        if gg==1
            e=own_eta_1970s(1:3); chatg=own_chat_1970s(1); hrs=Data.hoursf_1970s; gname='women''s';
        else
            e=own_eta_1970s(4:6); chatg=own_chat_1970s(2); hrs=Data.hoursm_1970s; gname='men''s';
        end
        decfac=ones(1,3);
        for jj=1:3
            for kk=0:9
                ay=1+10*(jj-1)+kk;
                decfac(jj)=decfac(jj)*exp(chatg+(e(1)+e(2)*ay+e(3)*ay^2)*hrs(jj)^Params.psi);
            end
        end
        fprintf('Reading 4 decade factor of %s human capital at the 1970s data hours, periods 1-3: %6.3f %6.3f %6.3f \n',gname,decfac)
    end

    % Grids: gridconfig 1 hours, human capital 21 points each on wide ranges (as for readings 1 and 3, whose human capital
    % moves several-fold), assets as for readings 1 and 3
    n_nf=51; n_nm=36; n_hf=21; n_hm=21;
    nf_grid=linspace(0,0.5,n_nf)';
    nm_grid=linspace(0.25,0.6,n_nm)';
    n_d=[n_nf,n_nm];
    n_a=[n_assets,n_hf,n_hm];
    d_grid=[nf_grid; nm_grid];
    simoptions.d_grid=d_grid;
    assets_lb=-60; assets_ub=30;
    hf_lb=0.01; hf_ub=10;
    hm_lb=0.1; hm_ub=20;
    n_assetsneg=round((n_assets-1)*(-assets_lb)/(assets_ub-assets_lb))+1;
    assets_grid=[linspace(assets_lb,0,n_assetsneg)'; linspace(0,assets_ub,n_assets-n_assetsneg+1)'];
    assets_grid(n_assetsneg+1)=[];
    n_hfbelow=round((n_hf-1)*(-log(hf_lb))/(log(hf_ub)-log(hf_lb)))+1;
    hf_grid=[exp(linspace(log(hf_lb),0,n_hfbelow))'; exp(linspace(0,log(hf_ub),n_hf-n_hfbelow+1))'];
    hf_grid(n_hfbelow+1)=[];
    n_hmbelow=round((n_hm-1)*(-log(hm_lb))/(log(hm_ub)-log(hm_lb)))+1;
    hm_grid=[exp(linspace(log(hm_lb),0,n_hmbelow))'; exp(linspace(0,log(hm_ub),n_hm-n_hmbelow+1))'];
    hm_grid(n_hmbelow+1)=[];
    a_grid=[assets_grid; hf_grid; hm_grid];
    simoptions.a_grid=a_grid;
    jequaloneDist=zeros([n_a,1],'gpuArray');
    jequaloneDist(n_assetsneg,n_hfbelow,n_hmbelow)=1; % age 20: no assets, h=1 for both

    % Runs: 0 = 1970s baseline, 1 = Experiment 1 (1990s eta, 1970s intercept), 3 = Experiment 1 with the whole 1990s law,
    % 2 = Experiment 2 (1990s rental rates)
    ResultsR4=struct();
    for ee=[0,1,3,2]
        if ee==1 || ee==3
            etavec=own_eta_1990s;
        else
            etavec=own_eta_1970s;
        end
        if ee==3
            chatvec=own_chat_1990s;
        else
            chatvec=own_chat_1970s;
        end
        Params.eta0f=etavec(1); Params.eta1f=etavec(2); Params.eta2f=etavec(3);
        Params.eta0m=etavec(4); Params.eta1m=etavec(5); Params.eta2m=etavec(6);
        Params.chatf=chatvec(1); Params.chatm=chatvec(2);
        if ee==2
            Params.pif=pi_1990s(1); Params.pim=pi_1990s(2);
        else
            Params.pif=pi_1970s(1); Params.pim=pi_1970s(2);
        end
        fprintf('\nReading 4, run %i (0=1970s baseline, 1=1990s eta, 3=1990s eta and intercept, 2=1990s gender gap) \n',ee)
        tic;
        [V,Policy]=ValueFnIter_Case1_FHorz(n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,[],vfoptions);
        fprintf('Value function iteration took %8.1f seconds \n',toc)
        fprintf('V at the age-20 state: %12.6f \n',V(n_assetsneg,n_hfbelow,n_hmbelow,1))
        StationaryDist=StationaryDist_FHorz_Case1(jequaloneDist,AgeWeightParamNames,Policy,n_d,n_a,n_z,N_j,pi_z,Params,simoptions);
        AgeConditionalStats=LifeCycleProfiles_FHorz_Case1(StationaryDist,Policy,FnsToEvaluate,Params,[],n_d,n_a,n_z,N_j,d_grid,a_grid,z_grid,simoptions);
        casename=['exp',num2str(ee)];
        ResultsR4.(casename).hoursf=gather(AgeConditionalStats.hoursf.Mean);
        ResultsR4.(casename).hoursm=gather(AgeConditionalStats.hoursm.Mean);
        ResultsR4.(casename).wagef=gather(AgeConditionalStats.wagef.Mean);
        ResultsR4.(casename).wagem=gather(AgeConditionalStats.wagem.Mean);
        ResultsR4.(casename).nf=gather(AgeConditionalStats.nf.Mean);
        ResultsR4.(casename).nm=gather(AgeConditionalStats.nm.Mean);
        ResultsR4.(casename).aprime=gather(AgeConditionalStats.aprime.Mean);
        ResultsR4.(casename).hf=gather(AgeConditionalStats.hf.Mean);
        ResultsR4.(casename).hm=gather(AgeConditionalStats.hm.Mean);
        ResultsR4.(casename).Params=Params;
        fprintf('  age     hours men   hours women   wage men   wage women \n')
        for jj=1:N_j
            fprintf('  %s   %9.1f   %9.1f     %8.2f   %8.2f \n',AgeLabels{jj},ResultsR4.(casename).hoursm(jj),ResultsR4.(casename).hoursf(jj),ResultsR4.(casename).wagem(jj),ResultsR4.(casename).wagef(jj))
        end
        fprintf('Life-cycle path (means) against the grid edges: \n')
        fprintf('  age     nf [%5.3f,%5.3f]   nm [%5.3f,%5.3f]   aprime [%6.1f,%6.1f]   hf [%6.3f,%6.3f]   hm [%6.3f,%6.3f] \n', ...
            nf_grid(1),nf_grid(end),nm_grid(1),nm_grid(end),assets_grid(1),assets_grid(end),hf_grid(1),hf_grid(end),hm_grid(1),hm_grid(end))
        for jj=1:N_j
            fprintf('  %s      %6.4f            %6.4f            %8.3f              %7.4f               %7.4f \n',AgeLabels{jj}, ...
                ResultsR4.(casename).nf(jj),ResultsR4.(casename).nm(jj),ResultsR4.(casename).aprime(jj),ResultsR4.(casename).hf(jj),ResultsR4.(casename).hm(jj))
        end
        clear V Policy StationaryDist
    end

    % Fit of the reading 4 baseline (16 points, as in doParts 1, 2, 6, 7 and 8) and Table 3
    base=ResultsR4.exp0;
    logdev=[log(base.hoursm./Data.hoursm_1970s), log(base.hoursf./Data.hoursf_1970s), log(base.wagem./Data.wagem_1970s), log(base.wagef./Data.wagef_1970s)];
    ResultsR4.exp0.fitdist=sqrt(mean(logdev.^2));
    fprintf('\nReading 4 1970s baseline: root mean squared log deviation from the 1970s data = %8.4f \n',ResultsR4.exp0.fitdist)
    fprintf('  age     hours men (data)    hours women (data)   wage men (data)   wage women (data) \n')
    for jj=1:N_j
        fprintf('  %s   %7.1f (%7.1f)   %7.1f (%7.1f)    %6.2f (%6.2f)    %6.2f (%6.2f) \n',AgeLabels{jj}, ...
            base.hoursm(jj),Data.hoursm_1970s(jj),base.hoursf(jj),Data.hoursf_1970s(jj),base.wagem(jj),Data.wagem_1970s(jj),base.wagef(jj),Data.wagef_1970s(jj))
    end
    Table3r4=zeros(4,5);
    Table3r4(1,:)=100*([Data.hoursf_1990s, mean(Data.hoursf_1990s)]./[Data.hoursf_1970s, mean(Data.hoursf_1970s)]-1);
    Table3r4(2,:)=100*([ResultsR4.exp1.hoursf, mean(ResultsR4.exp1.hoursf)]./[base.hoursf, mean(base.hoursf)]-1);
    Table3r4(3,:)=100*([ResultsR4.exp3.hoursf, mean(ResultsR4.exp3.hoursf)]./[base.hoursf, mean(base.hoursf)]-1);
    Table3r4(4,:)=100*([ResultsR4.exp2.hoursf, mean(ResultsR4.exp2.hoursf)]./[base.hoursf, mean(base.hoursf)]-1);
    fprintf('\nTable 3 under reading 4: change in hours worked per married woman (percent) \n')
    fprintf('                                     20-29    30-39    40-49    50-59    20-59 \n')
    fprintf('Data (Table A.2)                   %7.1f  %7.1f  %7.1f  %7.1f  %7.1f \n',Table3r4(1,:))
    fprintf('Experiment 1: 1990s eta            %7.1f  %7.1f  %7.1f  %7.1f  %7.1f \n',Table3r4(2,:))
    fprintf('Experiment 1: 1990s eta, intercept %7.1f  %7.1f  %7.1f  %7.1f  %7.1f \n',Table3r4(3,:))
    fprintf('Experiment 2: gender gap           %7.1f  %7.1f  %7.1f  %7.1f  %7.1f \n',Table3r4(4,:))
    fprintf('Share of the data''s 20-59 increase: Experiment 1 %5.1f%% (with the 1990s intercept %5.1f%%), Experiment 2 %5.1f%% (paper: 96%%, 18%%) \n', ...
        100*Table3r4(2,5)/Table3r4(1,5),100*Table3r4(3,5)/Table3r4(1,5),100*Table3r4(4,5)/Table3r4(1,5))

    save ./SavedOutput/Olivetti2006_reading4.mat ResultsR4 Table3r4 own_eta_1970s own_eta_1990s own_chat_1970s own_chat_1990s Data
end

fprintf('Olivetti2006: run finished (doPart=%s)\n',mat2str(doPart))
diary off
