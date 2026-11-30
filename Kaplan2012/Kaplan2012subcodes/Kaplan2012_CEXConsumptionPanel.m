function [panel, counts] = Kaplan2012_CEXConsumptionPanel(CEXdata, opts)
% Second output (optional): counts of the sample at each selection step, for Kaplan's Table 3 --
% interviews, CUs, CUs with four interviews, then CU-years after each screen.
% Build a CU-year nondurable-consumption panel from the CEX raw struct
% produced by ImportCEXdata, following the Kaplan (2012) / Krueger-Perri
% (2006) sample and consumption definitions.
%
% Sample definition (Kaplan 2012, Appendix A.2; Krueger-Perri 2006):
%   - keep CUs interviewed for four consecutive quarters (interview
%     numbers 2,3,4,5 -- the last digit of NEWID);
%   - assign a CU to survey year y if its 4th (final) interview took
%     place before April of year y+1 (i.e. final interview in Apr(y) to
%     Mar(y+1));
%   - the head is the CEX reference person if male; if the reference
%     person is female and the spouse is male, the spouse is treated as
%     the head (consistency with the PSID male-head convention);
%   - age screen (default 20-60) and annual-hours screen (default
%     520-5200, usual weekly hours x weeks worked) on the head.
%
% Consumption definition (Kaplan 2012, Appendix C.4 = Krueger-Perri 2006
% nondurables): food, alcoholic beverages, tobacco, personal care,
% fuels/utilities/public services, household operations, public
% transportation, gasoline and motor oil, apparel, education, reading,
% health services, miscellaneous. These are the CEX summary expenditure
% categories on the FMLI files:
%   - 1980-81 and 1990-2003 quarter files: <CAT>PQ + <CAT>CQ (previous +
%     current part of the 3-month reference window);
%   - 1984-89 quarter files: Z-prefixed 3-month totals (ZFOODTOT etc.;
%     NOT the ZTOTALX4-style annualized versions).
% Summing the four quarterly interviews gives the CU's annual flow.
% Using the FMLI summary categories (rather than MTBI UCC line items)
% matches Kaplan/Krueger-Perri exactly AND makes 1984-89 usable: BLS
% PUMD has no MTBI files for those years, but the FMLI summary
% variables are present.
%
% Kaplan's remaining selection criteria (viii) one-primary-earner and (x)
% minimum-wage are available as an OPTIONAL screen (default off):
%   - (viii) drop CUs where another member's 12-month wage income (MEMI
%     SALARYX) is at least half the head's;
%   - (x) drop CUs where the head's implied hourly wage (SALARYX /
%     annualhours) is below half the federal minimum wage for the year.
% BLS PUMD has no MEMI files for 1984-89, so those CU-years cannot be
% evaluated and PASS THROUGH the screens (with a printed count); Kaplan's
% own data (NBER extracts) had member earnings for all years. The $1M
% earnings screen is not applied (loses 0 obs in Kaplan's Table 3).
%
% Inputs
%   CEXdata  struct with fields .FMLI.Y<yyyy>Q<q> (always required) and
%            .MEMI.Y<yyyy>Q<q> (required when applyEarnerScreens=1) as
%            returned by ImportCEXdata (MTBI no longer used)
%   opts     optional struct with fields
%              .ageRange           head age kept, default [20 60]
%              .applyHoursScreen   default true
%              .hoursRange         default [520 5200]
%              .applyEarnerScreens default false; Kaplan criteria
%                                  (viii) + (x) as described above
%              .minWageByYear      [year, minwage] matrix (e.g. annual
%                                  FRED FEDMINNFRWG via getFredData);
%                                  required when applyEarnerScreens=1
%              .applyIncompleteReporterScreen
%                                  default false; drop CUs whose final
%                                  interview has RESPSTAT==2 (incomplete
%                                  income reporter). Krueger-Perri (2006)
%                                  impose this standard CEX restriction
%                                  (~10-20% of CUs); RESPSTAT is present
%                                  in all eras with 1 = complete,
%                                  2 = incomplete
%              .verbose            default true
%
% Output
%   panel  table with one row per CU-year:
%            year             assigned survey year (Kaplan rule)
%            cuid             CU identifier (= floor(NEWID/10))
%            nondurable       annual nondurable expenditures, nominal $
%            age_head         age of head (ref person or male spouse)
%            sex_head         1 male, 2 female (male incl. spouse-head)
%            headIsSpouse     1 if head recovered from male spouse
%            educ_head        raw CEX education code of head
%            educbucket       1 <HS, 2 HS, 3 some college, 4 college+
%            yrsEduc          years-of-schooling mapping of educ_head
%            potexp           age_head - yrsEduc - 6
%            race_head        raw CEX race code of head (1 = white)
%            fam_size, nlt18  family size, members under 18
%            oecd_scale       1 + 0.5*(adults-1) + 0.3*children
%            nondurable_pe    nondurable / oecd_scale
%            log_ndurable_pe  log of nondurable_pe (NaN if <= 0)
%            weight           FINLWT21 from the final interview
%            annualhours_head usual weekly hours x weeks worked
%            earn_head        head's 12-month wage income (MEMI SALARYX,
%                             final interview; NaN for 1984-89)
%            earn_secondmax   largest 12-month wage income among the
%                             other CU members (NaN for 1984-89)
%            nondurservices   nondurable + entertainment, household
%                             equipment, other lodging, other vehicle
%                             expenses, rented dwellings, imputed owned-
%                             home services (NaN for 1980-81)
%            totalexpenditure as nondurservices but owned-dwelling outlays
%                             and vehicle purchases replace the imputed
%                             home services
%
% The EDUC_REF/EDUCA2 coding changed with the 1996 survey product: files
% up to and including Y1996Q1 use the categorical 1-7 scheme; Y1996Q2 on
% use the 00/10-17 scheme. Both schemes were verified empirically against
% the raw FMLI value distributions.

if nargin<2 || isempty(opts), opts = struct(); end
if ~isstruct(opts)
    % Guard against the pre-rewrite call signature
    % Kaplan2012_CEXConsumptionPanel(CEXdata, nondurableUCCs): the UCC
    % list is no longer used.
    warning('Kaplan2012_CEXConsumptionPanel: second argument is no longer a UCC list; ignoring it');
    opts = struct();
end
if ~isfield(opts,'ageRange'),           opts.ageRange           = [20 60];    end
if ~isfield(opts,'applyHoursScreen'),   opts.applyHoursScreen   = true;       end
if ~isfield(opts,'hoursRange'),         opts.hoursRange         = [520 5200]; end
if ~isfield(opts,'applyEarnerScreens'), opts.applyEarnerScreens = false;      end
if ~isfield(opts,'minWageByYear'),      opts.minWageByYear      = [];         end
if ~isfield(opts,'applyOnePrimaryEarnerScreen'), opts.applyOnePrimaryEarnerScreen = true; end % with applyEarnerScreens: false keeps the two-earner CUs (Figure 11)
if ~isfield(opts,'applyIncompleteReporterScreen'), opts.applyIncompleteReporterScreen = false; end
if ~isfield(opts,'verbose'),            opts.verbose            = true;       end

if ~isfield(CEXdata,'FMLI')
    error('Kaplan2012_CEXConsumptionPanel: CEXdata must contain the FMLI field');
end

%% Column sets ----------------------------------------------------------
coreVars = {'NEWID','AGE_REF','AGE2','SEX_REF','SEX2','EDUC_REF','EDUCA2', ...
            'REF_RACE','RACE2','FAM_SIZE','PERSLT18','FINLWT21', ...
            'QINTRVMO','QINTRVYR','INC_HRS1','INC_HRS2','INCWEEK1','INCWEEK2', ...
            'RESPSTAT'};

% Krueger-Perri nondurable categories, in the two naming eras
pqStems = {'FOOD','ALCBEV','TOBACC','PERSCA','UTIL','HOUSOP','PUBTRA', ...
           'GASMO','APPAR','EDUCA','READ','HEALTH','MISC'};
pqVars  = [strcat(pqStems,'PQ'), strcat(pqStems,'CQ')];
zVars   = {'ZFOODTOT','ZALCBEVS','ZTOBACCO','ZPERCARE','ZUTILSPS', ...
           'ZHOUSEOP','ZPUBTRAN','ZGASMOTO','ZAPPAREL','ZEDUCATN', ...
           'ZREADING','ZHEALTH','ZMISCELS'};

% Kaplan's Appendix C.4 broader definitions (Figure 14): entertainment, household furnishings and equipment,
% other lodging, rented dwellings, owned dwellings, transportation and vehicle purchases, in the two naming
% eras, plus the owner's monthly rental equivalence of the home (RENTEQVX, all eras; empty in 1980-81)
pqStemsBroad = {'ENTERT','HOUSEQ','OTHLOD','RENDWE','OWNDWE','TRANS','VEHICL','CARTKN','CARTKU','OTHVEH'};
pqVarsBroad  = [strcat(pqStemsBroad,'PQ'), strcat(pqStemsBroad,'CQ')];
zVarsBroad   = {'ZENTRMNT','ZHOUSEFE','ZOTHRLOD','ZRENTDWL','ZOWNDWLL','ZTRANPRT','ZCARTRKN','ZCARTRKU','ZOTHRVEH'};

allVars = [coreVars, pqVars, zVars, pqVarsBroad, zVarsBroad, {'RENTEQVX'}];
nV      = numel(allVars);

%% Stack every FMLI quarter table into one numeric matrix ---------------
fmliFields = fieldnames(CEXdata.FMLI);
nF     = numel(fmliFields);
blocks = cell(nF,1);
fileYearsBlk = cell(nF,1);
fileQBlk     = cell(nF,1);
vehiclEraBlk = cell(nF,1);
for ff = 1:nF
    fn = fmliFields{ff};
    t  = CEXdata.FMLI.(fn);
    nr = height(t);
    M  = nan(nr, nV);
    for vv = 1:nV
        if ismember(allVars{vv}, t.Properties.VariableNames)
            col = t.(allVars{vv});
            if ~isnumeric(col)
                col = str2double(erase(string(col), '"'));
            end
            M(:,vv) = double(col);
        end
    end
    blocks{ff}       = M;
    fileYearsBlk{ff} = repmat(str2double(fn(2:5)), nr, 1);
    fileQBlk{ff}     = repmat(str2double(fn(7)),   nr, 1);
    % Files with VEHICL (to early 1994) report vehicle purchases as VEHICL and use OTHVEH for other vehicle
    % expenses; later files split purchases into CARTKN, CARTKU and OTHVEH (other vehicles)
    vehiclEraBlk{ff} = repmat(ismember('VEHICLPQ', t.Properties.VariableNames), nr, 1);
end
D        = vertcat(blocks{:});
fileYear = vertcat(fileYearsBlk{:});
fileQ    = vertcat(fileQBlk{:});
vehiclEra = vertcat(vehiclEraBlk{:});
clear blocks fileYearsBlk fileQBlk vehiclEraBlk

c = @(name) D(:, strcmp(allVars, name));   % column accessor

%% Per-interview 3-month nondurable total -------------------------------
pqBlock = D(:, ismember(allVars, pqVars));
zBlock  = D(:, ismember(allVars, zVars));
pqPresent = any(~isnan(pqBlock), 2);
zPresent  = any(~isnan(zBlock),  2);
pqSum = sum(pqBlock, 2, 'omitnan');
zSum  = sum(zBlock,  2, 'omitnan');
ndq = nan(size(pqSum));
ndq(pqPresent) = pqSum(pqPresent);
ndq(~pqPresent & zPresent) = zSum(~pqPresent & zPresent);

%% Per-interview 3-month broader totals (Kaplan Appendix C.4, Figure 14) --
% Category = previous + current part of the window (PQ+CQ) in the PQ/CQ files, the Z-variable in 1984-89.
% Missing parts count as zero, as in the nondurable sum.
pqCat = @(stem) sum([c([stem 'PQ']), c([stem 'CQ'])], 2, 'omitnan');
zEra  = ~pqPresent & zPresent;
catq  = @(stem, zname) pqCat(stem).*(~zEra) + sum(c(zname), 2, 'omitnan').*zEra;
entq   = catq('ENTERT', 'ZENTRMNT');
houseq = catq('HOUSEQ', 'ZHOUSEFE');
othlod = catq('OTHLOD', 'ZOTHRLOD');
rendwe = catq('RENDWE', 'ZRENTDWL');
owndwe = catq('OWNDWE', 'ZOWNDWLL');
transq = catq('TRANS',  'ZTRANPRT');
gasq   = catq('GASMO',  'ZGASMOTO');
pubq   = catq('PUBTRA', 'ZPUBTRAN');
vehpur = pqCat('CARTKN') + pqCat('CARTKU') + pqCat('OTHVEH');
vehiclq = pqCat('VEHICL');
vehpur(vehiclEra) = vehiclq(vehiclEra);
vehzq = sum([c('ZCARTRKN'), c('ZCARTRKU'), c('ZOTHRVEH')], 2, 'omitnan');
vehpur(zEra) = vehzq(zEra);
% Other vehicle expenses (finance charges, maintenance and repairs, insurance, rental and leases) =
% transportation less vehicle purchases, gasoline and motor oil, and public transportation (an identity in
% every era: exact against the four components wherever the files report them, 1984-89 and 1994 on)
othveh = transq - vehpur - gasq - pubq;
% Imputed services from the owned home: the owner's monthly rental equivalence x 3 (RENTEQVX; missing for
% renters, so zero; the 1980-81 files leave it empty for owners, so the measure is NaN there)
renteq = c('RENTEQVX');
renteq(isnan(renteq)) = 0;
renteq = 3*renteq;
% Nondurables plus services from durables: Kaplan also adds imputed services from vehicles, which needs the
% vehicle inventory files and a depreciation model; not built here (stated in the write-up)
ndsq = ndq + entq + houseq + othlod + othveh + rendwe + renteq;
ndsq(fileYear <= 1981) = NaN;
% Total expenditure: the same, with the imputed home services replaced by owned-dwelling outlays (mortgage
% interest, property taxes, maintenance, repairs, insurance) and vehicle purchases
totq = ndq + entq + houseq + othlod + othveh + rendwe + owndwe + vehpur;

%% Group interviews into CUs -------------------------------------------
% CRITICAL: NEWIDs are NOT unique across the full 1980-2004 stack -- BLS
% restarts the numbering (verified in the raw files: 1986Q4 uses NEWIDs
% 15-112k, colliding with 1980-81's 25-98k; 1984Q4 uses 284k-355k,
% colliding with 1990Q4's 318k-383k). Grouping on cuid alone therefore
% (a) merges two different households into an 8-interview group and drops
% BOTH, and (b) can splice a {2,3} from one era onto a {4,5} from another
% into a chimera "household". So interviews are clustered on cuid AND
% time: a genuine CU's four interviews sit in (near-)consecutive quarter
% files, while colliding NEWID reuses are years apart. A new cluster
% starts whenever the quarter index jumps by 3 or more.
newid = c('NEWID');
cuid  = floor(newid/10);
inum  = newid - 10*cuid;            % interview number, 2..5 in PUMD
tq    = 4*fileYear + fileQ;         % quarter index of the source file

[srt, ord] = sortrows([cuid, tq, inum]);
scuid = srt(:,1); stq = srt(:,2); sinum = srt(:,3);
n = numel(scuid);
grpStart = [true; (scuid(2:end) ~= scuid(1:end-1)) | ...
                  (stq(2:end) - stq(1:end-1) >= 3)];
grpId    = cumsum(grpStart);
nGrp     = grpId(end);
first    = find(grpStart);
last     = [first(2:end)-1; n];
sz       = last - first + 1;

% "Four completed consecutive interviews" = interview numbers exactly
% {2,3,4,5}: cluster of size 4, first 2, last 5, strictly increasing in
% time order (rows are time-sorted, so this also enforces that interview
% number increases with time).
mono = [true; diff(sinum) > 0];          % within-cluster monotonicity
monoOK = accumarray(grpId, mono | grpStart, [nGrp,1], @all);
fourOK = (sz==4) & (sinum(first)==2) & (sinum(last)==5) & monoOK;

% Annual nondurable = sum of the four 3-month totals (NaN if any quarter
% is missing its expenditure data)
ndqs     = ndq(ord);
ndAnnual = accumarray(grpId, ndqs, [nGrp,1]);
ndsAnnual = accumarray(grpId, ndsq(ord), [nGrp,1]);
totAnnual = accumarray(grpId, totq(ord), [nGrp,1]);

% All demographic / date fields are taken from the final (4th) interview
fIdx = ord(last);    % row index (in D) of each group's final interview

keepG = fourOK;
counts = struct();
counts.nInterviews = n;                          % interview records in the stacked files
counts.nCUs = nGrp;                              % consumer units (clusters of interviews)
counts.nCUsFourInterviews = nnz(fourOK);         % CUs with four completed consecutive interviews
if opts.verbose
    fprintf('CEX panel: %d CUs, %d with four completed interviews\n', nGrp, nnz(keepG));
end

fIdx     = fIdx(keepG);
ndAnnual = ndAnnual(keepG);
ndsAnnual = ndsAnnual(keepG);
totAnnual = totAnnual(keepG);
cuKept   = scuid(first(keepG));

%% Year assignment (Kaplan rule) ---------------------------------------
qyr = c('QINTRVYR'); qmo = c('QINTRVMO');
qyr = qyr(fIdx); qmo = qmo(fIdx);
qyr(qyr < 100) = qyr(qyr < 100) + 1900;   % 2-digit years pre-1996
year = qyr - (qmo <= 3);                  % before April -> previous year

%% Head definition (male ref person, else male spouse) ------------------
sex_ref = c('SEX_REF'); sex2 = c('SEX2');
sex_ref = sex_ref(fIdx); sex2 = sex2(fIdx);
useSpouse = (sex_ref==2) & (sex2==1);

% NOTE: cannot blend with vRef.*(~useSpouse) + vSp.*useSpouse — the
% spouse columns are NaN for CUs without a spouse and NaN*0 = NaN.
pickRef = @(vRef, vSp) subsasgnPick(vRef(fIdx), vSp(fIdx), useSpouse);
age_head  = pickRef(c('AGE_REF'),  c('AGE2'));
educ_head = pickRef(c('EDUC_REF'), c('EDUCA2'));
race_head = pickRef(c('REF_RACE'), c('RACE2'));
hrsWk     = pickRef(c('INC_HRS1'), c('INC_HRS2'));
wksYr     = pickRef(c('INCWEEK1'), c('INCWEEK2'));
sex_head  = sex_ref;
sex_head(useSpouse) = 1;

annualhours_head = hrsWk .* wksYr;

%% Education mapping (coding era follows the survey product) ------------
fy = fileYear(fIdx); fq = fileQ(fIdx);
oldCoding = (fy <= 1995) | (fy==1996 & fq==1);   % Y1996Q1 still uses 1-7

yrsEduc    = nan(size(educ_head));
educbucket = nan(size(educ_head));

% Pre-1996 product coding: 1 elementary, 2 HS 1-3yrs, 3 HS grad,
% 4 college 1-3yrs, 5 college grad, 6 >4yrs college, 7 never attended
oldYrs = [8 10 12 14 16 18 0];
for code = 1:7
    m = oldCoding & educ_head==code;
    yrsEduc(m) = oldYrs(code);
end
educbucket(oldCoding & ismember(educ_head,[1 2 7])) = 1;
educbucket(oldCoding & educ_head==3)                = 2;
educbucket(oldCoding & educ_head==4)                = 3;
educbucket(oldCoding & ismember(educ_head,[5 6]))   = 4;

% 1996+ product coding: 00 never attended, 10 1st-8th, 11 9th-12th no
% diploma, 12 HS grad, 13 some college, 14 associate's, 15 bachelor's,
% 16 master's, 17 professional/doctorate
newCodes = [0 10 11 12 13 14 15 16 17];
newYrs   = [0  8 10 12 13 14 16 18 20];
for kk = 1:numel(newCodes)
    m = ~oldCoding & educ_head==newCodes(kk);
    yrsEduc(m) = newYrs(kk);
end
educbucket(~oldCoding & ismember(educ_head,[0 10 11])) = 1;
educbucket(~oldCoding & educ_head==12)                 = 2;
educbucket(~oldCoding & ismember(educ_head,[13 14]))   = 3;
educbucket(~oldCoding & ismember(educ_head,[15 16 17]))= 4;

potexp = age_head - yrsEduc - 6;

%% Equivalence scale, weights ------------------------------------------
fam_size = c('FAM_SIZE'); fam_size = fam_size(fIdx);
nlt18    = c('PERSLT18'); nlt18    = nlt18(fIdx);
weight   = c('FINLWT21'); weight   = weight(fIdx);

adults     = max(fam_size - nlt18, 1);
oecd_scale = 1 + 0.5*(adults - 1) + 0.3*nlt18;

nondurable_pe = ndAnnual ./ oecd_scale;
log_nd_pe     = log(nondurable_pe);
log_nd_pe(~(nondurable_pe > 0)) = NaN;   % refunds can push the sum <= 0

%% Member earnings (MEMI) ----------------------------------------------
% Head's 12-month wage income and the largest wage income among the other
% CU members. Computed whenever the MEMI bucket is present (stored in the
% panel for later joint-moment work, and used by the optional earner
% screens below). MEMI SALARYX is "amount of wages or salary income
% received in the past 12 months, before deductions" per member; we use
% the CU's FINAL interview so the recall window lines up with the
% consumption year. The head member is matched via CU_CODE (1 = reference
% person, 2 = spouse; verified stable 1980-2003 in the BLS dictionary).
% BLS PUMD has no MEMI files for 1984-89: those CU-years keep NaN.
nKept = numel(fIdx);
earn_head      = nan(nKept,1);
earn_secondmax = nan(nKept,1);
hasMemi        = false(nKept,1);
if isfield(CEXdata,'MEMI')
    mFields = fieldnames(CEXdata.MEMI);
    mParts  = cell(numel(mFields),4);
    mNeed   = {'NEWID','CU_CODE','SALARYX'};
    for ffm = 1:numel(mFields)
        t = CEXdata.MEMI.(mFields{ffm});
        if ~all(ismember(mNeed, t.Properties.VariableNames))
            continue
        end
        for vv = 1:3
            col = t.(mNeed{vv});
            if ~isnumeric(col)
                col = str2double(erase(string(col), '"'));
            end
            mParts{ffm,vv} = double(col);
        end
        % quarter index of the source MEMI file, e.g. 'Y1991Q1'
        mParts{ffm,4} = repmat(4*str2double(mFields{ffm}(2:5)) ...
                               + str2double(mFields{ffm}(7)), height(t), 1);
    end
    okBlk = ~cellfun(@isempty, mParts(:,1));
    if any(okBlk)
        mNewid  = vertcat(mParts{okBlk,1});
        mCucode = vertcat(mParts{okBlk,2});
        mSalary = vertcat(mParts{okBlk,3});
        mTq     = vertcat(mParts{okBlk,4});
        mSalary(isnan(mSalary)) = 0;      % missing = no reported wage income

        % Match member records to the CU's FINAL interview on NEWID *and*
        % source quarter -- NEWIDs recycle across eras (see the grouping
        % note above), so NEWID alone can attach a different household's
        % members. Composite key: NEWID*1e4 + quarter index (quarter index
        % < 1e4 and NEWID*1e4 well inside double precision).
        finalKey = newid(fIdx)*1e4 + tq(fIdx);
        mKey     = mNewid*1e4 + mTq;
        headCode = 1 + double(useSpouse);   % CU_CODE of the head member
        [tfm, locm] = ismember(mKey, finalKey);
        locm = locm(tfm); mCucode = mCucode(tfm); mSalary = mSalary(tfm);
        isHeadRow = mCucode == headCode(locm);
        earn_head      = accumarray(locm(isHeadRow),  mSalary(isHeadRow),  [nKept,1], @max, NaN);
        earn_secondmax = accumarray(locm(~isHeadRow), mSalary(~isHeadRow), [nKept,1], @max, 0);
        hasMemi        = accumarray(locm, 1, [nKept,1]) > 0;
        earn_secondmax(~hasMemi) = NaN;
    end
end

%% Screens --------------------------------------------------------------
keep = ~isnan(year);
counts.nAfterYear = nnz(keep);
keep = keep & age_head >= opts.ageRange(1) & age_head <= opts.ageRange(2);
nAfterAge = nnz(keep);
counts.nAfterAge = nAfterAge;
if opts.applyHoursScreen
    keep = keep & annualhours_head >= opts.hoursRange(1) ...
                & annualhours_head <= opts.hoursRange(2);
end
counts.nAfterHours = nnz(keep);
counts.nDropOnePrimaryEarner = 0;
counts.nDropMinWage = 0;
counts.nDropIncompleteReporter = 0;
if opts.verbose
    fprintf('CEX panel: %d after age screen, %d after hours screen\n', ...
            nAfterAge, nnz(keep));
end

% Optional Kaplan earner screens: (viii) one primary earner and (x)
% minimum wage. CU-years without MEMI (1984-89) cannot be evaluated and
% pass through; NaN comparisons evaluate false, so a CU with MEMI but no
% identifiable head member also passes rather than being dropped blind.
if opts.applyEarnerScreens
    if ~isfield(CEXdata,'MEMI')
        error('Kaplan2012_CEXConsumptionPanel: applyEarnerScreens=1 requires CEXdata.MEMI -- re-run the slim merge with the MEMI bucket');
    end
    if isempty(opts.minWageByYear)
        error('Kaplan2012_CEXConsumptionPanel: applyEarnerScreens=1 requires opts.minWageByYear = [year, minwage] (e.g. annual FRED FEDMINNFRWG via getFredData)');
    end
    % (viii): a second earner making at least half the head's earnings
    opeFail = hasMemi & (earn_secondmax >= 0.5*earn_head);
    % (x): head's implied hourly wage below half the year's minimum wage
    [tfw, mwidx] = ismember(year, opts.minWageByYear(:,1));
    mw = nan(nKept,1);
    mw(tfw) = opts.minWageByYear(mwidx(tfw),2);
    wageFail = hasMemi & ((earn_head ./ annualhours_head) < 0.5*mw);
    if opts.verbose
        fprintf('CEX panel: earner screens drop %d (one-primary-earner) + %d (min-wage) of the age/hours-kept sample; %d CU-years pass through unevaluated (no MEMI, 1984-89)\n', ...
                nnz(keep & opeFail), nnz(keep & wageFail & ~opeFail), nnz(keep & ~hasMemi));
    end
    if opts.applyOnePrimaryEarnerScreen
        counts.nDropOnePrimaryEarner = nnz(keep & opeFail);
        counts.nDropMinWage = nnz(keep & wageFail & ~opeFail);
        keep = keep & ~opeFail & ~wageFail;
    else % keep the two-earner CUs (Kaplan's Figure 11); they are identified later by earn_secondmax >= 0.5*earn_head
        counts.nDropMinWage = nnz(keep & wageFail);
        keep = keep & ~wageFail;
    end
end

% Optional complete-income-reporter screen (Krueger-Perri 2006 standard
% CEX restriction): drop CUs whose final interview is flagged as an
% incomplete income reporter (RESPSTAT==2). CUs with unknown status pass
% through (RESPSTAT is present in all eras, so NaN normally means the
% slim merge predates the column's addition).
if opts.applyIncompleteReporterScreen
    respstat = c('RESPSTAT');
    respstat = respstat(fIdx);
    if all(isnan(respstat))
        error('Kaplan2012_CEXConsumptionPanel: applyIncompleteReporterScreen=1 but RESPSTAT is all-NaN -- re-run the slim merge (fulldataload(2)=1) so the FMLI bucket includes RESPSTAT');
    end
    incompFail = respstat == 2;
    if opts.verbose
        fprintf('CEX panel: incomplete-income-reporter screen drops %d; %d pass through with unknown RESPSTAT\n', ...
                nnz(keep & incompFail), nnz(keep & isnan(respstat)));
    end
    counts.nDropIncompleteReporter = nnz(keep & incompFail);
    keep = keep & ~incompFail;
end
counts.nPanel = nnz(keep);

%% Assemble -------------------------------------------------------------
panel = table( ...
    year(keep), cuKept(keep), ndAnnual(keep), ...
    age_head(keep), sex_head(keep), double(useSpouse(keep)), ...
    educ_head(keep), educbucket(keep), yrsEduc(keep), potexp(keep), ...
    race_head(keep), fam_size(keep), nlt18(keep), oecd_scale(keep), ...
    nondurable_pe(keep), log_nd_pe(keep), weight(keep), ...
    annualhours_head(keep), earn_head(keep), earn_secondmax(keep), ...
    'VariableNames', {'year','cuid','nondurable', ...
        'age_head','sex_head','headIsSpouse', ...
        'educ_head','educbucket','yrsEduc','potexp', ...
        'race_head','fam_size','nlt18','oecd_scale', ...
        'nondurable_pe','log_ndurable_pe','weight','annualhours_head', ...
        'earn_head','earn_secondmax'});
% Kaplan's broader consumption definitions (Appendix C.4, Figure 14), annual nominal $ per CU
panel.nondurservices = ndsAnnual(keep);
panel.totalexpenditure = totAnnual(keep);

if opts.verbose
    yrsIn = unique(panel.year)';
    fprintf('CEX panel: %d CU-years over %d survey years (%d-%d)\n', ...
            height(panel), numel(yrsIn), min(yrsIn), max(yrsIn));
    % Diagnostics for the MEMI earnings match: the non-NaN share should be
    % roughly the sample share of years with MEMI files (~0.75-0.8; NaN
    % for 1984-88), and the median should be a sensible nominal male
    % annual wage income. A share near 1 would indicate wrong-era MEMI
    % matches (recycled NEWIDs).
    earnOK = ~isnan(panel.earn_head);
    if any(earnOK)
        fprintf('CEX panel: earn_head non-NaN share %.3f, median (non-NaN) %.0f\n', ...
                mean(earnOK), median(panel.earn_head(earnOK)));
    else
        fprintf('CEX panel: earn_head all NaN (no MEMI bucket in CEXdata?)\n');
    end
end

end


function out = subsasgnPick(vRef, vSp, useSp)
% out = vRef, except rows where useSp is true take vSp.
out = vRef;
out(useSp) = vSp(useSp);
end
