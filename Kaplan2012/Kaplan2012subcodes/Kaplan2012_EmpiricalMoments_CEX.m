% Kaplan2012_EmpiricalMoments_CEX
%
% Builds the CEX-sourced empirical moments used in the Kaplan (2012) GMM
% estimation: the life-cycle profile of mean nondurable consumption, its
% variance and autocovariance structure, and its covariances with wages
% and hours from the joint PSID-CEX construction.
%
% Expects in the workspace:
%   fulldataload  (1x3 vector; element 2: 2 = re-import missing per-year
%                 intermediates and re-run the slim merge, <=1 = load the
%                 cached CEXdata.mat and rebuild only the panel/moments)
%
% Produces in the workspace:
%   TargetMoments_CEX  struct of moments, ready to be merged into the
%                      global TargetMoments
%
% Side files written:
%   ./Data/CEXdata.mat   (raw CEX struct from ImportCEXdata)
%   ./Data/CEXpanel.mat  (CU-year nondurable consumption panel)
%
% Notes
%   Consumption follows Kaplan (2012) pg 477 / Appendix C.4: total
%   nondurable expenditures per the Krueger-Perri (2006) category
%   definition, with the OECD-modified equivalence scale. The CU-year
%   aggregation (four-completed-interviews sample, Kaplan's year
%   assignment, head definition, screens) lives in
%   Kaplan2012_CEXConsumptionPanel.

%% CEX data import
% CEX: Consumption Expenditure Survey
% I use the "Public Use Microdata" (PUMD) version of CEX. Not the full confidential microdata.
% There is both "interview" and "diary" data.
% CE data are collected by the Census Bureau for the Bureau of Labor Statistics (BLS) in two surveys,
% the Interview Survey for major and/or recurring items, and the Diary Survey for more minor or
% frequently purchased items.

if fulldataload(2)==2
    % Resumable per-year import. Each year's slice is cached to
    % ./Data/CEXintermediates/CEXdata_YYYY.mat so a mid-run crash (or an
    % added year) doesn't re-parse the entire 1980-2003 range. Delete a
    % per-year file to force that year to be re-imported.
    % 2004 is included only to obtain the Y2004Q1 interview tables, which
    % hold Oct-Dec 2003 expenditures; without them calendar year 2003 fails
    % the 12-month coverage filter. 2004 itself never forms a panel year
    % (its Q2-Q4 rows are filtered out downstream).
    yearRange = 1980:2004;
    % CEX raw data lives in the shared archive Matlab_Codes/DataSets/CEX
    % (see its README.txt for layout; also used by KovacsLowMoran2021).
    % Relative path assumes we run from the Kaplan2012 folder; fall back to
    % the absolute path otherwise.
    cexRawDir = '../../DataSets/CEX/';
    if exist(cexRawDir, 'dir') ~= 7
        cexRawDir = '/home/kmarshallbanana/Dropbox/Matlab_Codes/DataSets/CEX/';
    end
    interDir  = './Data/CEXintermediates';
    if exist(interDir, 'dir') ~= 7
        mkdir(interDir);
    end
    nYears = numel(yearRange);
    
    % --- Phase 1: build any missing per-year intermediate files ---------
    for kk = 1:nYears
        yy        = yearRange(kk);
        cacheFile = fullfile(interDir, sprintf('CEXdata_%d.mat', yy));
        if exist(cacheFile, 'file') == 2
            fprintf('[%2d/%2d] cached  %d\n', kk, nYears, yy);
            continue
        end
        fprintf('[%2d/%2d] importing %d...', kk, nYears, yy);
        t0       = tic;
        yy_str   = num2str(yy);
        yearData = ImportCEXdata(cexRawDir, yy_str, yy_str); %#ok<NASGU>
        save(cacheFile, 'yearData', '-v7.3');
        fprintf(' done in %.1fs\n', toc(t0));
    end
    
    % --- Phase 2: merge every per-year intermediate into one CEXdata ----
    % justMergeNecessaryCEX toggles between two merge strategies:
    %   0 = full merge      : keep every bucket/column from every year. This
    %                         is faithful to the raw import but the combined
    %                         struct is huge and runs the desktop out of
    %                         memory (EXPN/PARA/DIARY + all MTBI columns).
    %   1 = slim merge      : keep only the two buckets and short column
    %                         lists that Kaplan2012_CEXConsumptionPanel
    %                         actually reads. One full year is in memory at a
    %                         time; the accumulating struct stays small.
    % Both write ./Data/CEXdata.mat with a variable named CEXdata, so the
    % load branch below and the panel builder are unchanged.
    justMergeNecessaryCEX = 1;

    if justMergeNecessaryCEX==0
        % Two shapes of top-level bucket to walk:
        %   shallow (2 levels): bucket.Y<yyyy>Q<q>
        %   deep    (3 levels): bucket.<code>.Y<yyyy>[Q<q>]
        shallowBuckets = {'FMLI','MTBI','MEMI','ITBI','ITII','NTAXI'};
        deepBuckets    = {'EXPN','PARA','DIARY'};
        knownBuckets   = [shallowBuckets, deepBuckets];

        CEXdata = struct();
        for kk = 1:nYears
            yy        = yearRange(kk);
            cacheFile = fullfile(interDir, sprintf('CEXdata_%d.mat', yy));
            loaded    = load(cacheFile, 'yearData');
            yd        = loaded.yearData;

            % Paranoia guard: warn (once per year) if the year struct has a
            % top-level bucket not in our hardcoded merge list -- would be
            % silently ignored otherwise.
            newBuckets = setdiff(fieldnames(yd), knownBuckets);
            if ~isempty(newBuckets)
                warning('mergeCEX: unrecognised bucket(s) in yearData for %d: %s (ignored)', ...
                        yy, strjoin(newBuckets, ', '));
            end

            for bb = 1:numel(shallowBuckets)
                b = shallowBuckets{bb};
                if ~isfield(yd, b), continue, end
                if ~isfield(CEXdata, b), CEXdata.(b) = struct(); end
                leaves = fieldnames(yd.(b));
                for ll = 1:numel(leaves)
                    CEXdata.(b).(leaves{ll}) = yd.(b).(leaves{ll});
                end
            end

            for bb = 1:numel(deepBuckets)
                b = deepBuckets{bb};
                if ~isfield(yd, b), continue, end
                if ~isfield(CEXdata, b), CEXdata.(b) = struct(); end
                codes = fieldnames(yd.(b));
                for cc = 1:numel(codes)
                    code = codes{cc};
                    if ~isfield(CEXdata.(b), code), CEXdata.(b).(code) = struct(); end
                    leaves = fieldnames(yd.(b).(code));
                    for ll = 1:numel(leaves)
                        CEXdata.(b).(code).(leaves{ll}) = yd.(b).(code).(leaves{ll});
                    end
                end
            end

            fprintf('[%2d/%2d] merged   %d\n', kk, nYears, yy);
        end
        save ./Data/CEXdata.mat CEXdata -v7.3

    else
        % Slim merge. Keep only what Kaplan2012_CEXConsumptionPanel reads
        % (FMLI: demographics + interview dates + head/spouse work vars +
        % the Krueger-Perri summary expenditure categories in both naming
        % eras -- PQ/CQ for 1980-81 & 1990-2003, Z-vars for 1984-89).
        % MTBI is kept for reference/diagnostics only; the panel builder
        % no longer uses it. Column lists mirror the sets in
        % Kaplan2012_CEXConsumptionPanel.m -- keep in sync if those change.
        pqStems = {'FOOD','ALCBEV','TOBACC','PERSCA','UTIL','HOUSOP', ...
                   'PUBTRA','GASMO','APPAR','EDUCA','READ','HEALTH','MISC'};
        fmliWant = [{'NEWID','AGE_REF','AGE2','SEX_REF','SEX2', ...
                     'EDUC_REF','EDUCA2','REF_RACE','RACE2', ...
                     'FAM_SIZE','PERSLT18','FINLWT21', ...
                     'QINTRVMO','QINTRVYR', ...
                     'INC_HRS1','INC_HRS2','INCWEEK1','INCWEEK2', ...
                     'RESPSTAT'}, ...
                    strcat(pqStems,'PQ'), strcat(pqStems,'CQ'), ...
                    {'ZFOODTOT','ZALCBEVS','ZTOBACCO','ZPERCARE', ...
                     'ZUTILSPS','ZHOUSEOP','ZPUBTRAN','ZGASMOTO', ...
                     'ZAPPAREL','ZEDUCATN','ZREADING','ZHEALTH','ZMISCELS'}, ...
                    strcat({'ENTERT','HOUSEQ','OTHLOD','RENDWE','OWNDWE','TRANS', ...
                            'VEHICL','CARTKN','CARTKU','OTHVEH'},'PQ'), ...
                    strcat({'ENTERT','HOUSEQ','OTHLOD','RENDWE','OWNDWE','TRANS', ...
                            'VEHICL','CARTKN','CARTKU','OTHVEH'},'CQ'), ...
                    {'ZENTRMNT','ZHOUSEFE','ZOTHRLOD','ZRENTDWL','ZOWNDWLL', ...
                     'ZTRANPRT','ZCARTRKN','ZCARTRKU','ZOTHRVEH','RENTEQVX'}]; % broader definitions, Kaplan's Figure 14
        mtbiWant = {'NEWID','UCC','COST','REF_MO','REF_YR'};
        % MEMI member records feed the head/second-earner 12-month wage
        % income (panel columns earn_head / earn_secondmax and the
        % optional Kaplan one-primary-earner + min-wage screens). No MEMI
        % files exist for 1984-89; the merge simply skips them.
        memiWant = {'NEWID','MEMBNO','CU_CODE','SALARYX','AGE','SEX'};
        slimBuckets = struct('FMLI', {fmliWant}, 'MTBI', {mtbiWant}, 'MEMI', {memiWant});
        bnames = fieldnames(slimBuckets);

        CEXdata = struct('FMLI', struct(), 'MTBI', struct(), 'MEMI', struct());
        for kk = 1:nYears
            yy        = yearRange(kk);
            cacheFile = fullfile(interDir, sprintf('CEXdata_%d.mat', yy));
            loaded    = load(cacheFile, 'yearData');
            yd        = loaded.yearData;
            clear loaded

            for bb = 1:numel(bnames)
                b = bnames{bb};
                if ~isfield(yd, b), continue, end
                want   = slimBuckets.(b);
                leaves = fieldnames(yd.(b));
                for ll = 1:numel(leaves)
                    t    = yd.(b).(leaves{ll});
                    have = intersect(want, t.Properties.VariableNames, 'stable');
                    t    = t(:, have);   % subset columns only
                    % Intermediates built before the importCEX_interviewfile
                    % quote-stripping fix hold 1996+ columns as quoted strings
                    % (str2double('"1996"') is NaN, so the importer left them
                    % as text). Convert them to numeric here so the panel
                    % builder sees numbers regardless of intermediate vintage.
                    for cc = 1:numel(have)
                        col = t.(have{cc});
                        if ~isnumeric(col)
                            t.(have{cc}) = str2double(erase(string(col), '"'));
                        end
                    end
                    CEXdata.(b).(leaves{ll}) = t;
                end
            end

            clear yd
            fprintf('[%2d/%2d] slim-merged %d\n', kk, nYears, yy);
        end
        save ./Data/CEXdata.mat CEXdata -v7.3
    end
else
    load ./Data/CEXdata.mat
end


%% CEX nondurable consumption panel
% CU-year panel following the Kaplan (2012) / Krueger-Perri (2006) sample
% definition: CUs with four completed consecutive interviews, assigned to
% survey year y if the 4th interview took place before April of y+1.
% Nondurable consumption = sum of the 13 Krueger-Perri FMLI summary
% expenditure categories over the four interviews (this matches Kaplan's
% Appendix C.4 definition exactly and, unlike the earlier UCC/MTBI route,
% also covers 1984-89 where BLS PUMD has no MTBI files). Head = male
% reference person, or the male spouse when the reference person is
% female. Age screen 20-60 and annual-hours screen 520-5200 applied in
% the panel builder. See Kaplan2012_CEXConsumptionPanel for details and
% the documented deviations (no one-primary-earner or min-wage screen).
% Optional Kaplan selection criteria (viii) one-primary-earner and (x)
% minimum-wage: flip applyEarnerScreens to 1 to impose them (needs the
% MEMI bucket in the slim merge -- re-run the merge if CEXdata.mat
% predates its addition -- plus a FRED pull for the minimum wage).
% 1984-89 CU-years pass through unevaluated either way (no MEMI files).
cexPanelOpts = struct();
cexPanelOpts.applyEarnerScreens = 1;
% Complete-income-reporter restriction (Krueger-Perri 2006; drops CUs
% with RESPSTAT==2, ~10-20% of the sample). NOTE: requires a slim merge
% that includes the RESPSTAT column -- re-run once with fulldataload(2)=2
% if CEXdata.mat predates its addition (the panel builder errors with a
% clear message otherwise).
cexPanelOpts.applyIncompleteReporterScreen = 1;
if cexPanelOpts.applyEarnerScreens==1
    % Federal Minimum Hourly Wage for Nonfarm Workers, annual averages
    % (same series and getFredData call pattern as the PSID build).
    % datevec rather than year(): the CPS moments script leaves a bare
    % variable named `year` in the shared base workspace, which would
    % shadow the year() function on a same-session re-run.
    MinWage = getFredData('FEDMINNFRWG', '1980-01-01', '2004-12-31', 'lin', 'a');
    mw_dv = datevec(MinWage.Dates);
    cexPanelOpts.minWageByYear = [mw_dv(:,1), MinWage.Data];
end
[CEXpanel, counts_cex] = Kaplan2012_CEXConsumptionPanel(CEXdata, cexPanelOpts);
% Kaplan's CEX sample covers survey years 1980-2003. The 2004 interview
% files are loaded only so that CUs finishing their rotation in early
% 2004 can be assigned to 2003; CUs assigned to survey year 2004 itself
% are out of sample.
CEXpanel = CEXpanel(CEXpanel.year >= 1980 & CEXpanel.year <= 2003, :);
save ./Data/CEXpanel.mat CEXpanel

% Sample-selection counts for Kaplan's Table 3 (CEX column): the panel builder's counts, then the CU-years
% left after the survey-year window and after the restrictions applied at the moment stage (male head,
% education known, experience 3-38; Kaplan2012_CEXMomentsFromPanel), and the final regression sample
% (also needing consumption, race and a positive weight)
counts_cex.nAfterSurveyYears = height(CEXpanel);
cexT3male = (CEXpanel.sex_head == 1);
counts_cex.nAfterMale = nnz(cexT3male);
cexT3educ = cexT3male & ~isnan(CEXpanel.educbucket);
counts_cex.nAfterEducation = nnz(cexT3educ);
cexT3exp = cexT3educ & ismember(CEXpanel.potexp, 3:38);
counts_cex.nAfterExperience = nnz(cexT3exp);
counts_cex.nFinal = nnz(cexT3exp & ~isnan(CEXpanel.log_ndurable_pe) & ~isnan(CEXpanel.race_head) & CEXpanel.weight > 0);
save ./SavedOutput/Kaplan2012_Table3counts_CEX.mat counts_cex

% The same panel without the one-primary-earner screen, for Kaplan's Figure 11 (single-earner, two-earner and
% full samples); a CU is single-earner unless a second earner made at least half the head's earnings
cexPanelOpts_allearners = cexPanelOpts;
cexPanelOpts_allearners.applyOnePrimaryEarnerScreen = 0;
cexPanelOpts_allearners.verbose = 0;
CEXpanel_allearners = Kaplan2012_CEXConsumptionPanel(CEXdata, cexPanelOpts_allearners);
CEXpanel_allearners = CEXpanel_allearners(CEXpanel_allearners.year >= 1980 & CEXpanel_allearners.year <= 2003, :);
save ./Data/CEXpanel_allearners.mat CEXpanel_allearners


%% Build CEX-sourced target moments (Steps 1-3, 6)
% The moment assembly lives in Kaplan2012_CEXMomentsFromPanel (factored
% out so the bootstrap, Kaplan2012_BootstrapMoments, can re-run it per
% CU-resampling draw by perturbing CEXpanel.weight):
%   Step 1  first-stage residual regression on log(nondurable per equiv)
%   Step 2  mean life-cycle profile (experience-dummy coefficients)
%   Step 3  variance profile (within-experience residual variance)
%   Step 4  autocov  -- SKIPPED, CEX is a rotating panel (max 4 quarters
%           per CU), so within-person autocovariance across years is not
%           available from CEX alone
%   Step 5  cross-cov with wages / hours / wealth  -- SKIPPED, requires
%           the joint CEX-PSID imputation approach (Blundell-Pistaferri-
%           Preston 2008), out of scope for this pass
%   Step 6  consumption Lorenz + Gini on CPI-deflated levels
%
% Field name is `consumption`, matching the FnsToEvaluate slot in
% Kaplan2012.m.
%
% CPI-U (FRED CPIAUCSL, annual, base-2000) fetched here ONCE and passed
% in as a table -- the bootstrap re-runs the moments function many times
% and must not hit FRED per draw. (datevec not year(): the CPS script's
% bare `year` variable shadows the year() function on same-session
% re-runs.)
cpi_base_year = 2000;
CPI = getFredData('CPIAUCSL', '1980-01-01', '2003-12-31', 'lin', 'a');
cpi_dv     = datevec(CPI.Dates);
cpi_values = CPI.Data / CPI.Data(cpi_dv(:,1) == cpi_base_year);
cpiTable   = [cpi_dv(:,1), cpi_values];
% Kaplan2012_DataSensitivity deflates CEX consumption and wages with the same table (its cohort-effects and
% raw profiles do not absorb inflation the way the year dummies do)
save ./Data/CEXcpi.mat cpiTable

TargetMoments_CEX = Kaplan2012_CEXMomentsFromPanel(CEXpanel, cpiTable);

