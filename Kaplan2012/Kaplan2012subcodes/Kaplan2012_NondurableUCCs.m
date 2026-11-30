function [uccList, categoryTable] = Kaplan2012_NondurableUCCs()
% *** SUPERSEDED (Aug 2026) -- NO LONGER USED BY THE REPLICATION ***
% Kaplan (2012) Appendix C.4 reveals that his nondurable definition is the
% Krueger-Perri (2006) list of CEX summary expenditure CATEGORIES, which
% exist directly as FMLI columns (FOODPQ/CQ etc., Z-vars for 1984-89).
% Kaplan2012_CEXConsumptionPanel now sums those columns, which matches the
% paper exactly, avoids UCC classification error, and covers 1984-89
% (years with no MTBI files in BLS PUMD). This UCC-level list is kept only
% for reference / possible future line-item work.
%
% Returns the list of 6-digit BLS Universal Classification Codes (UCCs)
% previously used to define "nondurable consumption".
%
% Kaplan (2012), pg 477, defines consumption as "total nondurable
% expenditures" without specifying an exact UCC list in the main text. The
% classification below follows the standard convention in the
% consumption-inequality literature (Krueger and Perri 2006; Blundell,
% Pistaferri and Preston 2008; Heathcote, Storesletten and Violante 2010;
% Aguiar and Hurst 2013).
%
% PRELIMINARY LIST. Some of the UCC ranges are interpolations of the
% category boundaries that ought to be validated against the official BLS
% UCC dictionary distributed with the PUMD download (shared archive):
%       Matlab_Codes/DataSets/CEX/ce_pumd_interview_diary_dictionary.xlsx
% Refinements just amount to editing the ranges in the local
% `addCategory` helper calls below.
%
% Outputs:
%   uccList        - column vector of UCC codes treated as nondurable
%   categoryTable  - table with columns Name, FirstUCC, LastUCC, Nondurable
%                    that documents the classification used. Useful for
%                    sanity-checking what was in/out, and for swapping in
%                    alternative consumption definitions later.

%% ------------------------------------------------------------------
%  Step 1: build the master category table.
%% ------------------------------------------------------------------
%  Each row is a contiguous block of UCC codes assigned to one CE
%  expenditure category, with a flag indicating whether the category
%  contributes to "nondurable" consumption under our definition. The
%  numeric ranges below are inclusive at both ends.

cat = {};

% ---- Food at home (cereals, bakery, meat, dairy, eggs, produce, etc.) --
% Food at home spans roughly 190112-190904 in older codings and 790210-790900
% in some intervals. We use the broad block that covers cereals, meats,
% poultry, fish, eggs, dairy, fruits, vegetables, and other-food-at-home.
cat = addCategory(cat, 'FoodAtHome',              190100, 190904, true);
cat = addCategory(cat, 'FoodAtHomeExtra',         790210, 790900, true);  % alternative coding used in some years

% ---- Food away from home (restaurant meals, board, school lunches) -----
cat = addCategory(cat, 'FoodAwayFromHome',        190901, 190905, true);
cat = addCategory(cat, 'FoodAwayFromHome2',       200110, 200900, true);

% ---- Alcoholic beverages (at home and away) ----------------------------
cat = addCategory(cat, 'AlcoholAtHome',           790310, 790320, true);
cat = addCategory(cat, 'AlcoholAway',             200900, 200999, true);

% ---- Tobacco and smoking supplies --------------------------------------
cat = addCategory(cat, 'Tobacco',                 630110, 630220, true);

% ---- Utilities: electricity, natural gas, water, fuel oil, telephone ---
% These categories are the "service flow" portion of housing and are
% standard nondurable inclusions.
cat = addCategory(cat, 'Electricity',             260111, 260112, true);
cat = addCategory(cat, 'NaturalGas',              260211, 260212, true);
cat = addCategory(cat, 'FuelOilOther',            250111, 250904, true);
cat = addCategory(cat, 'WaterSewer',              270211, 270213, true);
cat = addCategory(cat, 'Telephone',               270101, 270106, true);

% ---- Household operating expenses (cleaning, laundry, supplies) --------
cat = addCategory(cat, 'HouseholdOperations',     280110, 280990, true);

% ---- Apparel services (dry-clean, repair) excluded; clothing itself is
%      mixed durable/nondurable and we follow Krueger-Perri in EXCLUDING it
cat = addCategory(cat, 'Apparel',                 360110, 410903, false);

% ---- Vehicle fuel (gasoline, motor oil) --------------------------------
cat = addCategory(cat, 'GasolineMotorOil',        470111, 470220, true);

% ---- Public transportation (intercity bus, train, taxi, air, subway) ---
cat = addCategory(cat, 'PublicTransportation',    530110, 530901, true);

% ---- Personal care services and supplies -------------------------------
cat = addCategory(cat, 'PersonalCare',            650110, 650901, true);

% ---- Reading (newspapers, magazines, books) ----------------------------
cat = addCategory(cat, 'Reading',                 660110, 660901, true);

% ---- Pharmaceuticals (prescription drugs, OTC) — Krueger-Perri INCLUDE -
cat = addCategory(cat, 'Drugs',                   540311, 540413, true);

% ---- Housing structure (rent, mortgage interest, property tax, owned
%      dwellings): EXCLUDED — it is a durable / asset flow
cat = addCategory(cat, 'Shelter',                 210000, 230999, false);
cat = addCategory(cat, 'OwnedDwellings',          220110, 220900, false);

% ---- Household furnishings and equipment: EXCLUDED — durable goods -----
cat = addCategory(cat, 'HouseholdFurnishings',    290110, 350901, false);

% ---- Vehicle purchases, finance, maintenance: EXCLUDED — durable -------
cat = addCategory(cat, 'VehiclePurchases',        450110, 460902, false);
cat = addCategory(cat, 'VehicleMaintenance',      480110, 520900, false);

% ---- Health: insurance premiums and durable medical equipment EXCLUDED -
%      (drugs alone are included above; services optional, currently
%      excluded as services rather than nondurables)
cat = addCategory(cat, 'HealthInsurance',         580111, 580114, false);
cat = addCategory(cat, 'MedicalServices',         550110, 570901, false);

% ---- Entertainment EXCLUDED (mostly durables: TVs, pets, sports gear) --
cat = addCategory(cat, 'Entertainment',           600110, 620902, false);

% ---- Education EXCLUDED (tuition is large, lumpy, partly an investment)
cat = addCategory(cat, 'Education',               670110, 670901, false);

% ---- Cash contributions, insurance, pensions EXCLUDED — not consumption
cat = addCategory(cat, 'CashContribOther',        680110, 800900, false);

%% ------------------------------------------------------------------
%  Step 2: build the table and expand the nondurable ranges
%% ------------------------------------------------------------------
%  Convert the cell-of-rows accumulator into a real table for output,
%  then enumerate the codes in every range marked nondurable.

categoryTable = cell2table(cat, ...
    'VariableNames', {'Name','FirstUCC','LastUCC','Nondurable'});

% Pull just the nondurable rows and unfold their [first, last] ranges
% into one big list. We use arrayfun + colon to stay vectorised: each
% row contributes a row vector first:last, and we concatenate.
ndRows = categoryTable(categoryTable.Nondurable, :);
ranges = arrayfun(@(a,b) (a:b), ndRows.FirstUCC, ndRows.LastUCC, ...
                  'UniformOutput', false);
uccList = unique([ranges{:}])';   % column vector, sorted, deduplicated

end


function cat = addCategory(cat, name, firstUCC, lastUCC, isNondurable)
% Append one row to the category accumulator. Kept as a local helper so
% the master table at the top reads as plain documentation.
cat(end+1, :) = {name, firstUCC, lastUCC, isNondurable};
end
