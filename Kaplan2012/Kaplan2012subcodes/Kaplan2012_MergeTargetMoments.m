function TM = Kaplan2012_MergeTargetMoments(A, Bs)
% Merge two TargetMoments structs at the VARIABLE level: the group fields
% (AllStats / AgeConditionalStats / CustomModelStats / ...) are combined
% variable-by-variable rather than copied wholesale. A plain top-level
% field copy (TM.(group)=B.(group)) silently DESTROYS the first survey's
% variables whenever two surveys share a group name -- e.g. the CEX
% AgeConditionalStats (consumption) would replace the PSID
% AgeConditionalStats (pretaxearnings/hoursworked/wage/Assets).
% Second input wins on a variable-name collision (there are none across
% the Kaplan2012 surveys).
%
% Used by Kaplan2012.m (PSID + CEX + CPS merge) and per-draw by
% Kaplan2012_BootstrapMoments.

TM = A;
grps = fieldnames(Bs);
for gg = 1:numel(grps)
    g = grps{gg};
    if ~isfield(TM, g)
        TM.(g) = Bs.(g);
    else
        flds = fieldnames(Bs.(g));
        for ff = 1:numel(flds)
            TM.(g).(flds{ff}) = Bs.(g).(flds{ff});
        end
    end
end

end
