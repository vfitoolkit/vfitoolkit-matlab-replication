% Kaplan2012_EmpiricalMoments_CPS
%
% Builds the CPS-sourced empirical moments used in the Kaplan (2012) GMM
% estimation: the life-cycle profile of the cross-sectional distribution
% of annual hours of work, used in the Section 7 analysis.
%
% Expects in the workspace:
%   fulldataload  (1x3 vector; element 3: 2 = re-pull the extract from
%                 IPUMS (needs ipums_api_key), <=1 = load the cached
%                 CPSdata.mat and rebuild only the moments; if that cache
%                 is missing or was made by an older ImportCPSdata, it is
%                 first rebuilt by re-parsing the saved extract
%                 ./Data/CPS/ipums_cps_20261108_174056)
%
% Produces in the workspace:
%   TargetMoments_CPS  struct of moments, ready to be merged into the
%                      global TargetMoments
%
% Side files written:
%   ./Data/CPSdata.mat   (struct from ImportCPSdata)
%   ./SavedOutput/Kaplan2012_CPSFigure3.mat   (Kaplan's Figure 3 series)
%
% Required IPUMS-CPS variables:
%   YEAR, ASECFLAG, ASECWT, WKSWORK1, UHRSWORKLY,
%   SEX, AGE, EDUC (moments), and
%   MARST, NCHILD, LABFORCE, EMPSTAT, OWNERSHP, RACE (Figure 3)

%% IPUMS CPS data import
% Public Use Microdata of the CPS. Uses survey years 1976-2008.

% Kaplan (2012), pg 503: A.4 Current Population Survey
% CPS data are used for the analysis of the distribution of hours over the
% life cycle in Section 7. My CPS sample is from the Integrated Public Use
% Microdata Series (IPUMS) (http://cps.ipums.org/cps/) collection of the
% March Outgoing Rotation Group surveys. IPUMS creates a set of
% individual-level and household-level sample weights. I use the individual
% weights in all calculations. The key variables that are used are usual
% hours worked per week last year (UHRSWORK) and actual weeks worked last
% year (WKSWORK1). From these variables, I construct a measure of annual
% hours worked. I use data from the 1976-2008 surveys. For the analysis in
% Section 7, the only selection criterion that I impose is to restrict
% attention to males.
%
% Robert: Appears UHRSWORK is now called UHRSWORKLY

if fulldataload(3)==2
    % Pull the CPS extract directly from IPUMS via their Extract API.
    % Requires an IPUMS API key, which must be supplied via the
    % workspace variable `ipums_api_key` (set this in Kaplan2012.m, e.g.
    %   ipums_api_key = 'your-key-here';
    % ). Generate a key at https://account.ipums.org/api_keys after
    % creating a free IPUMS account.
    %
    % Variables requested:
    %   YEAR, ASECFLAG, ASECWT   - sample identification and weights
    %   WKSWORK1, UHRSWORKLY     - components of annual hours
    %   SEX, AGE, EDUC           - males-only filter, life-cycle index
    %   MARST, NCHILD, LABFORCE, EMPSTAT, OWNERSHP, RACE
    %                            - Kaplan's Figure 3: the subgroups of panel
    %                              (a) (married, children, in the labor force,
    %                              own house) and the cells of the
    %                              within/between decomposition in panels
    %                              (b)-(c) (his footnote 34: employment, labor
    %                              force status, education, marital status,
    %                              number of children, home ownership, race)
    %
    % Survey years 1976-2008 matches Kaplan (2012) pg 503.
    %
    % getIPUMSdata downloads the extract to ./Data/CPS/, parses it, and
    % keeps the raw files (7th argument 1). The parsed struct is cached as
    % ./Data/CPSdata.mat for subsequent runs.
    cpsVarList = {'YEAR','ASECFLAG','ASECWT','WKSWORK1','UHRSWORKLY', ...
                  'SEX','AGE','EDUC', ...
                  'MARST','NCHILD','LABFORCE','EMPSTAT','OWNERSHP','RACE'};
    CPSdata = getIPUMSdata(ipums_api_key, 'cps', cpsVarList, 1976, 2008, ...
                           'asec', 1, './Data/CPS/', [], struct('datatype','rawdata'));
    save ./Data/CPSdata.mat CPSdata
else
    % Use the cached parse ./Data/CPSdata.mat only if it was made by the
    % current ImportCPSdata (which records .datatype; older parses let a
    % blank field shift its neighbours and ignored implied decimals).
    % Otherwise re-parse the saved extract (no IPUMS key or internet needed)
    % and replace the cache.
    usecache=0;
    if exist('./Data/CPSdata.mat','file')==2
        load ./Data/CPSdata.mat CPSdata
        if isfield(CPSdata,'datatype') && strcmp(CPSdata.datatype,'rawdata')
            usecache=1;
        end
    end
    if usecache==0
        fprintf('CPS: re-parsing the saved extract ./Data/CPS/ipums_cps_20261108_174056 (cached CPSdata.mat missing or made by an older ImportCPSdata)\n')
        CPSdata = ImportCPSdata('./Data/CPS/ipums_cps_20261108_174056', struct('datatype','rawdata'));
        save ./Data/CPSdata.mat CPSdata
    end
end


%% Pull the column vectors we need into the workspace
% Defensive check: the new extract must contain SEX/AGE/EDUC in addition
% to the original variables. Error helpfully if missing.
requiredFields = {'YEAR','ASECFLAG','ASECWT','WKSWORK1','UHRSWORKLY', ...
                  'SEX','AGE','EDUC'};
missing = requiredFields(~isfield(CPSdata, requiredFields));
if ~isempty(missing)
    error(['Kaplan2012_EmpiricalMoments_CPS: the IPUMS CPS extract is ', ...
           'missing required variables: %s. Re-pull the extract with ', ...
           'these variables included; see the IPUMS instructions in ', ...
           'Kaplan2012.m.'], strjoin(missing, ', '));
end

% Each ImportCPSdata field carries a .value vector for the column.
year     = CPSdata.YEAR.value(:);
sex      = CPSdata.SEX.value(:);          % 1 = male, 2 = female
age      = CPSdata.AGE.value(:);
educCode = CPSdata.EDUC.value(:);         % IPUMS EDUC code (3-digit)
uhrs     = CPSdata.UHRSWORKLY.value(:);   % usual hours per week last year
wks      = CPSdata.WKSWORK1.value(:);     % weeks worked last year
asecwt   = CPSdata.ASECWT.value(:);       % individual-level ASEC weight
asecflag = CPSdata.ASECFLAG.value(:);     % 1 = ASEC, 2 = March basic

% Approximate years of schooling from the IPUMS EDUC code. Unknown codes
% return NaN and the row drops out of the sample mask below.
yrsEduc = mapIPUMS_EDUC_to_years(educCode);

% Annual hours = usual weekly hours * weeks worked last year. The "last
% year" lag is the IPUMS convention: survey year Y reports labour-market
% behaviour for year Y-1.
annualHours = uhrs .* wks;

%% Sample mask
% Kaplan (2012), pg 503: "the only selection criterion that I impose is
% to restrict attention to males". On top of that we require:
%   - the survey-year window 1976-2008 he uses,
%   - that the row is from the ASEC sample (not the March basic),
%   - positive ASEC weight,
%   - non-missing AGE and EDUC,
%   - valid UHRSWORKLY and WKSWORK1 (the IPUMS NIU codes for these are
%     999 and 0, both of which fall outside the natural ranges below).
mask = (sex == 1) ...
     & (year >= 1976) & (year <= 2008) ...
     & (asecflag == 1) ...
     & (asecwt > 0) ...
     & ~isnan(yrsEduc) ...
     & (age >= 16) & (age <= 90) ...
     & (uhrs >= 1) & (uhrs <= 168) ...
     & (wks  >= 1) & (wks  <= 52)  ...
     & (annualHours > 0);

% Slice the kept rows. Everything from here on is one vector per record.
h    = annualHours(mask);
ageS = age(mask);
wS   = asecwt(mask);
expS = ageS - yrsEduc(mask) - 6;   % potential labour market experience

% Sample-selection feedback (mirrors the PSID/CEX build diagnostics)
fprintf('CPS sample: %d male ASEC person-years kept of %d extract records (survey years %d-%d)\n', ...
        nnz(mask), numel(mask), min(year(mask)), max(year(mask)));
fprintf('CPS sample: weighted mean annual hours %.0f (sanity: ~1900-2200; below the 29-64 core because ages 16-90 are kept)\n', ...
        sum(wS.*h)/sum(wS));

%% Cross-sectional hours moments by age cell
% Kaplan uses potential experience 3-38 as the life-cycle variable. The
% VFI Toolkit's AgeConditionalStats are indexed by model age j=1..N_j;
% Kaplan2012.m sets the model so j=1 corresponds to real age 29 and
% retirement is at j=Jr=37. We therefore compute hours moments by real
% age in [29, 64] and place the results at the matching model-age column.
% Retirement-age columns stay NaN, signalling no target.
%
% For each cell we store:
%   QuantileCutoffs  decile boundaries  (9 x N_j)
%   QuantileMeans    decile bin means   (10 x N_j)
%   LorenzCurve      Lorenz at 1 pp grid (100 x N_j)
%   Gini             scalar              (1 x N_j)
%
% All weighted by ASECWT.

initialAge = 29;        % Kaplan2012.m: "Initial age is age 29"
N_j        = 66;        % Kaplan2012.m: N_j = 66
Jr         = 37;        % Kaplan2012.m: Jr = 37, so working ages are 1..36

nQuantiles = 10;
nLorenz    = 100;
nCutoffs   = nQuantiles - 1;
minCell    = 50;        % skip an age cell with fewer kept observations

QuantileCutoffs = nan(nCutoffs,  N_j);
QuantileMeans   = nan(nQuantiles, N_j);
LorenzCurve     = nan(nLorenz,   N_j);
GiniByAge       = nan(1,         N_j);
cellCount       = zeros(1,       N_j);

for j = 1:(Jr-1)
    realAge = initialAge + (j - 1);  % 29..64
    inCell  = (ageS == realAge);
    cellCount(j) = nnz(inCell);
    if nnz(inCell) < minCell
        continue;
    end
    hj = h(inCell);
    wj = wS(inCell);

    [QuantileCutoffs(:, j), QuantileMeans(:, j)] = ...
        weightedQuantileStats(hj, wj, nQuantiles);

    [LorenzCurve(:, j), GiniByAge(j)] = ...
        weightedLorenzAndGini(hj, wj, nLorenz);
end

% Cell-coverage and moments feedback
popCells = ~isnan(GiniByAge(1:Jr-1));
fprintf('CPS moments: %d of %d working-age cells populated (real ages %d-%d); obs per cell %d-%d\n', ...
        nnz(popCells), Jr-1, initialAge, initialAge+Jr-2, ...
        min(cellCount(popCells)), max(cellCount(popCells)));
fprintf('CPS moments: hours Gini by age ranges %.3f-%.3f (Kaplan Sec 7: hours dispersion falls sharply over the first ~15 years)\n', ...
        min(GiniByAge(popCells)), max(GiniByAge(popCells)));
fprintf('CPS moments built (hours QuantileCutoffs/QuantileMeans/LorenzCurve/Gini by age).\n');

%% Assemble TargetMoments_CPS
% Field names follow the VFI Toolkit convention
%   TargetMoments.AgeConditionalStats.<FnsToEvaluateName>.<StatName>
% with FnsToEvaluateName = 'hoursworked' to match FnsToEvaluate.hoursworked in Kaplan2012.m.
TargetMoments_CPS = struct();
TargetMoments_CPS.AgeConditionalStats.hoursworked.QuantileCutoffs = QuantileCutoffs;
TargetMoments_CPS.AgeConditionalStats.hoursworked.QuantileMeans   = QuantileMeans;
TargetMoments_CPS.AgeConditionalStats.hoursworked.LorenzCurve     = LorenzCurve;
TargetMoments_CPS.AgeConditionalStats.hoursworked.Gini            = GiniByAge;

%% Kaplan's Figure 3: features of the hours distribution over the life cycle
% Kaplan (2012) Section 7 and Appendix D. By AGE (not experience), raw (not
% residual) logs, males, ASEC weights, the same sample as above.
%   (a) variance of log annual hours: all, married, not married, no children,
%       children, in the labor force, own house
%   (b) total variance = within-group E_X[V(log H|X)] + between-group
%       V_X[E(log H|X)], X = cells of employment status, labor force status,
%       education, marital status, number of children (0,1,2,3+), home
%       ownership and race (his footnote 34)
%   (c) cumulative change in the within-group variance from the first age,
%       split as in his Appendix D eq (13): the composition effect at age t is
%       E_t[V_{t-1}(log H|X)] - E_{t-1}[V_{t-1}(log H|X)] (over the cells seen at
%       both ages, age-t weights renormalized on them), and the change in the
%       cell variances is the remainder
%   (d) V(log annual hours) = V(log weeks per year) + V(log usual hours per
%       week) + 2 COV(log weeks, log hours per week)
%   (e) correlation of log weeks per year and log usual hours per week
%   (f) 90-50 and 50-10 ratios of annual hours
fig3ages = 22:55;
nA3 = numel(fig3ages);
logH3   = log(h);
logWk3  = log(wks(mask));
logHpw3 = log(uhrs(mask));
marst3  = CPSdata.MARST.value(:);    marst3  = marst3(mask);    % 1-2 married (spouse present/absent)
nchild3 = CPSdata.NCHILD.value(:);   nchild3 = nchild3(mask);   % own children in household
lf3     = CPSdata.LABFORCE.value(:); lf3     = lf3(mask);       % 2 = in the labor force
emp3    = CPSdata.EMPSTAT.value(:);  emp3    = emp3(mask);      % 1,10,12 employed; 20-22 unemployed; 30+ not in LF
own3    = CPSdata.OWNERSHP.value(:); own3    = own3(mask);      % 10 = owned or being bought
race3   = CPSdata.RACE.value(:);     race3   = race3(mask);     % 100 white, 200 black
yrs3    = yrsEduc(mask);
married3 = (marst3==1 | marst3==2);
subgroupMask = {true(size(h)), married3, ~married3, nchild3==0, nchild3>0, lf3==2, own3==10};
subgroupName = {'All','Married','Not married','No children','Children','In labor force','Own house'};
empcat3  = 1*(emp3==1 | emp3==10 | emp3==12) + 2*(emp3>=20 & emp3<=22) + 3*(emp3>=30);
educcat3 = 1 + (yrs3>=12) + (yrs3>=13) + (yrs3>=16);
racecat3 = 1*(race3==100) + 2*(race3==200) + 3*(race3~=100 & race3~=200);
[~, ~, cell3] = unique([empcat3, lf3, educcat3, double(married3), min(nchild3,3), double(own3==10), racecat3], 'rows');
nCell3 = max(cell3);

varBySubgroup = nan(numel(subgroupName), nA3);
varTotal = nan(1,nA3); varWithin = nan(1,nA3); varBetween = nan(1,nA3);
cellVar3 = nan(nCell3, nA3); cellShare3 = zeros(nCell3, nA3);
varWeeks = nan(1,nA3); varHpw = nan(1,nA3); covWkHpw = nan(1,nA3); corrWkHpw = nan(1,nA3);
ratio9050 = nan(1,nA3); ratio5010 = nan(1,nA3);
for aa = 1:nA3
    inA = (ageS == fig3ages(aa));
    % (a) variance of log annual hours by subgroup
    for gg = 1:numel(subgroupName)
        ing = inA & subgroupMask{gg};
        if nnz(ing) < 50, continue, end
        wg = wS(ing); yg = logH3(ing);
        mg = sum(wg.*yg)/sum(wg);
        varBySubgroup(gg,aa) = sum(wg.*(yg-mg).^2)/sum(wg);
    end
    w = wS(inA); y = logH3(inA); c = cell3(inA);
    mu = sum(w.*y)/sum(w);
    varTotal(aa) = sum(w.*(y-mu).^2)/sum(w);
    % (b) within/between decomposition over the cells
    sw = accumarray(c, w, [nCell3,1]);
    mc = accumarray(c, w.*y, [nCell3,1]) ./ sw;
    vc = accumarray(c, w.*y.^2, [nCell3,1]) ./ sw - mc.^2;
    vc(vc<0) = 0; % rounding in single-observation cells
    fc = sw / sum(sw);
    present = sw > 0;
    varWithin(aa)  = sum(fc(present).*vc(present));
    varBetween(aa) = sum(fc(present).*(mc(present)-mu).^2);
    cellVar3(present,aa) = vc(present);
    cellShare3(:,aa) = fc;
    % (d)-(e) weeks per year and usual hours per week
    yk = logWk3(inA); yp = logHpw3(inA);
    mk = sum(w.*yk)/sum(w); mp = sum(w.*yp)/sum(w);
    varWeeks(aa) = sum(w.*(yk-mk).^2)/sum(w);
    varHpw(aa)   = sum(w.*(yp-mp).^2)/sum(w);
    covWkHpw(aa) = sum(w.*(yk-mk).*(yp-mp))/sum(w);
    corrWkHpw(aa) = covWkHpw(aa)/sqrt(varWeeks(aa)*varHpw(aa));
    % (f) 90-50 and 50-10 ratios of annual hours (weighted percentiles)
    [hs, ordh] = sort(h(inA));
    cwh = cumsum(w(ordh))/sum(w);
    p10 = hs(find(cwh>=0.10,1)); p50 = hs(find(cwh>=0.50,1)); p90 = hs(find(cwh>=0.90,1));
    ratio9050(aa) = p90/p50;
    ratio5010(aa) = p50/p10;
end
% (c) composition effect (Appendix D eq 13), cumulated from the first age
compEffect = zeros(1,nA3); varEffect = zeros(1,nA3);
for aa = 2:nA3
    both = ~isnan(cellVar3(:,aa-1)) & cellShare3(:,aa) > 0;
    fnew = cellShare3(both,aa) / sum(cellShare3(both,aa));
    fold = cellShare3(both,aa-1) / sum(cellShare3(both,aa-1));
    compEffect(aa) = sum(cellVar3(both,aa-1) .* (fnew - fold));
    varEffect(aa)  = (varWithin(aa) - varWithin(aa-1)) - compEffect(aa);
end
CPSFigure3 = struct();
CPSFigure3.ages = fig3ages;
CPSFigure3.subgroupName = subgroupName;
CPSFigure3.varBySubgroup = varBySubgroup;
CPSFigure3.varTotal = varTotal;
CPSFigure3.varWithin = varWithin;
CPSFigure3.varBetween = varBetween;
CPSFigure3.withinChange = cumsum([0, diff(varWithin)]);
CPSFigure3.compositionEffect = cumsum(compEffect);
CPSFigure3.varianceEffect = cumsum(varEffect);
CPSFigure3.varWeeks = varWeeks;
CPSFigure3.varHoursPerWeek = varHpw;
CPSFigure3.twoCovWeeksHoursPerWeek = 2*covWkHpw;
CPSFigure3.corrWeeksHoursPerWeek = corrWkHpw;
CPSFigure3.ratio9050 = ratio9050;
CPSFigure3.ratio5010 = ratio5010;
save ./SavedOutput/Kaplan2012_CPSFigure3.mat CPSFigure3
fprintf('CPS Figure 3: variance of log annual hours %.3f at age %d, %.3f at age %d; within-group share of the fall %.2f; composition share of the within fall %.2f\n', ...
        varTotal(1), fig3ages(1), varTotal(end), fig3ages(end), ...
        (varWithin(1)-varWithin(end))/(varTotal(1)-varTotal(end)), -CPSFigure3.compositionEffect(end)/(varWithin(1)-varWithin(end)));


% ====================================================================
%  Local helpers
% ====================================================================

function yrs = mapIPUMS_EDUC_to_years(educ)
% IPUMS EDUC (3-digit code) -> approximate years of schooling. Mapping
% based on the IPUMS docs at https://cps.ipums.org/cps-action/variables/EDUC.
% Unknown / NIU codes (0, 1, 999) return NaN.
yrs = nan(size(educ));
yrs(educ == 2)   = 0;    % None or preschool
yrs(educ == 10)  = 4;    % Grades 1-4
yrs(educ == 11)  = 1;
yrs(educ == 12)  = 2;
yrs(educ == 13)  = 3;
yrs(educ == 14)  = 4;
yrs(educ == 20)  = 6;    % Grades 5-6
yrs(educ == 21)  = 5;
yrs(educ == 22)  = 6;
yrs(educ == 30)  = 8;    % Grades 7-8
yrs(educ == 31)  = 7;
yrs(educ == 32)  = 8;
yrs(educ == 40)  = 9;    % Grade 9
yrs(educ == 50)  = 10;   % Grade 10
yrs(educ == 60)  = 11;   % Grade 11
yrs(educ == 70)  = 12;   % Grade 12 (no diploma)
yrs(educ == 71)  = 12;
yrs(educ == 72)  = 12;
yrs(educ == 73)  = 12;   % High school diploma / GED
yrs(educ == 80)  = 13;   % Some college, < 1 yr
yrs(educ == 81)  = 13;   % Some college, no degree
yrs(educ == 90)  = 14;   % 2 yrs college
yrs(educ == 91)  = 14;   % Associate degree, occupational
yrs(educ == 92)  = 14;   % Associate degree, academic
yrs(educ == 100) = 15;   % 3 yrs college
yrs(educ == 110) = 16;   % Bachelor's degree
yrs(educ == 111) = 16;   % 4 yrs college
yrs(educ == 120) = 17;   % 5+ yrs college
yrs(educ == 121) = 17;
yrs(educ == 122) = 18;   % Master's degree
yrs(educ == 123) = 18;
yrs(educ == 124) = 19;   % Professional degree
yrs(educ == 125) = 20;   % Doctorate
end


function [cutoffs, binMeans] = weightedQuantileStats(x, w, nQ)
% Weighted quantile cutoffs and weighted bin means for an nQ-quantile
% partition. x and w are equal-length column vectors; cutoffs is
% (nQ-1)x1 and binMeans is nQ x 1.
%
% Strategy: sort once; build the empirical weighted CDF; locate each
% quantile target with linear interpolation; map each observation to a
% bin using `discretize`; bin-mean via two accumarray calls.
[xs, idx] = sort(x(:));
ws = w(idx);
cumw = cumsum(ws);
totw = cumw(end);

targets = ((1:nQ-1)') / nQ * totw;
% interp1 with [0; cumw] -> [xs(1); xs] gives a monotone inverse-CDF.
cutoffs = interp1([0; cumw], [xs(1); xs], targets, 'linear', xs(end));

edges = [-Inf; cutoffs; Inf];
bin   = discretize(xs, edges);
binSumX = accumarray(bin, xs .* ws, [nQ, 1]);
binSumW = accumarray(bin, ws,       [nQ, 1]);
binMeans = binSumX ./ max(binSumW, eps);
end


function [lor, gini] = weightedLorenzAndGini(x, w, n)
% Weighted Lorenz curve at n equally-spaced cumulative-population shares
% (1/n, 2/n, ..., 1) and the corresponding Gini via the trapezoid rule.
[xs, idx] = sort(x(:));
ws = w(idx);
totw = sum(ws);
totx = sum(xs .* ws);

cumw = cumsum(ws)   / totw;
cumx = cumsum(xs.*ws) / totx;

grid = (1:n)' / n;
lor  = interp1([0; cumw], [0; cumx], grid, 'linear', 'extrap');

% Gini = 1 - 2 * area under the Lorenz curve
gini = 1 - 2 * trapz([0; cumw], [0; cumx]);
end
