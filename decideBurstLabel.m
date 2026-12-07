function [lab, biased] = decideBurstLabel(P, minKeep, minMisfire)
%DECIDEBURSTLABEL  Turn class probabilities into labels, leaning toward reject.
%
%   P          - N x 3 probabilities in the order keep, misfire, reject
%   minKeep    - a "keep" call needs P(keep) >= minKeep, otherwise reject
%   minMisfire - a "misfire" call needs P(misfire) >= minMisfire, otherwise reject
%
%   Reflects the reviewer's rule: when the increase (or its absence) is not
%   clear, reject. biased marks bursts that were moved to reject by this rule.

cats = {'keep','misfire','reject'};
[~, b] = max(P, [], 2);
lab = categorical(cats(b)', cats);
biased = (lab == 'keep' & P(:,1) < minKeep) | (lab == 'misfire' & P(:,2) < minMisfire);
lab(biased) = 'reject';
end
