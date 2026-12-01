function test_adjust_comparison_p()
%TEST_ADJUST_COMPARISON_P  Holm is the default and does not assume independence.

this_dir = fileparts(mfilename('fullpath'));
if ~isempty(this_dir)
    addpath(this_dir);
end

raw = [0.04 0.01];
[holm, holm_name] = adjust_comparison_p(raw);
assert(strcmp(holm_name, 'holm'), 'The default correction is not Holm.');
assert(abs(holm(1) - 0.04) < 1e-12 && abs(holm(2) - 0.02) < 1e-12, ...
    'Holm did not multiply the ordered p-values by the remaining tests.');

[sidak, sidak_name] = adjust_comparison_p(raw, 'holm-sidak');
assert(strcmp(sidak_name, 'holm-sidak'), 'holm-sidak was not recognized.');
expected_sidak_small = 1 - (1 - 0.01) ^ 2;
assert(abs(sidak(2) - expected_sidak_small) < 1e-12, ...
    'Holm-Sidak did not use the step-down Sidak value.');
assert(holm(2) > sidak(2), ...
    'Holm was not more conservative than Holm-Sidak on the smaller p.');

[bonferroni, ~] = adjust_comparison_p(raw, 'bonferroni');
assert(abs(bonferroni(2) - 0.02) < 1e-12 && abs(bonferroni(1) - 0.08) < 1e-12, ...
    'Bonferroni did not multiply every p by the family size.');

% The larger raw p has the smaller BH candidate, so the smaller raw p is
% pulled up to that shared adjusted value.
[bh, bh_name] = adjust_comparison_p([0.021 0.04], 'bh');
assert(strcmp(bh_name, 'bh'), 'Benjamini-Hochberg was not recognized.');
assert(abs(bh(1) - 0.04) < 1e-12 && abs(bh(2) - 0.04) < 1e-12, ...
    'Benjamini-Hochberg did not enforce the tail minimum.');

[alias, alias_name] = adjust_comparison_p(0.01, 'FDR');
assert(strcmp(alias_name, 'bh') && abs(alias - 0.01) < 1e-12, ...
    'A one-test family or the FDR alias was not left unchanged.');
missing = adjust_comparison_p([nan 0.2], 'holm');
assert(isnan(missing(1)) && abs(missing(2) - 0.2) < 1e-12, ...
    'A missing p entered the family.');

rejected = false;
try
    adjust_comparison_p(0.01, 'tukey');
    rejected = true;
catch
end
assert(~rejected, 'An unknown correction was accepted.');

script_text = fileread(fullfile(this_dir, ...
    'Plot_acg_population_nonoscillatory_description.m'));
assert(~isempty(strfind(script_text, 'comparison_correction = ''holm''')), ...
    'The two-group comparisons do not default to Holm.');
start = strfind(script_text, 'function stats = assign_holm_by_group');
stop = strfind(script_text, 'function [kept_names, kept_titles, lines] = features_for_area_anova');
assert(~isempty(start) && ~isempty(stop) && stop > start, ...
    'The two-group adjustment function was not found.');
body = script_text(start:stop - 1);
assert(~isempty(strfind(body, 'adjust_comparison_p')), ...
    'The two-group family does not use the selected correction.');
assert(isempty(strfind(body, 'holm_sidak_adjust')), ...
    'The two-group family still always uses Holm-Sidak.');

disp('test_adjust_comparison_p passed')
end
