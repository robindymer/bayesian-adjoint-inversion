% Sensitivity of the inverse-crime Laplace posterior (m = 36, m_p = 26) to the prior scale gamma and
% the noise level eta. For each case, as in run_laplace_pcn.m: the Hessian H of U at a_true (26 Hv
% products), one Newton step from a_true as a_MAP (close to the MAP for inverse-crime data), and the
% Laplace approximation N(a_MAP, H^-1). No noise inflation (no model error). Reports the 95 %
% coverage of a_true in the VW and VS regions (step nodes excluded), the median |a_MAP - a_true|/std
% and the median std in the VW region, and the relative error of a_MAP.
%
% cases (rows [gammaFactor, eta]) can be set before calling. Saved to
% results/sensitivity_inverse_crime.mat (table T, and aMap, std of every case).

bayesDir = fileparts(mfilename('fullpath'));
addpath(bayesDir);
m = 36; m_p = 26;
if ~exist('cases', 'var'), cases = [0.5 0.02; 1 0.02; 2 0.02; 1 0.01; 1 0.04]; end

x = linspace(-10, 10, m_p)';
step = abs(x + 5) < 1e-9 | abs(x - 6) < 1e-9;
vw = x > -5 & x < 6 & ~step;
vs = ~vw & ~step;
q = 1.959964;
nCase = size(cases, 1);
aMaps = zeros(m_p, nCase); stds = zeros(m_p, nCase);
covVW = zeros(nCase, 1); covVS = covVW; medDev = covVW; medStd = covVW; relErr = covVW;
for k = 1:nCase
    g = cases(k, 1); eta = cases(k, 2);
    [prob, noise, aTrue] = setup_bayes_problem(m, m_p, eta, 1);
    prior = smoothness_prior(m_p, g*1e-3);
    post = posterior(prob, noise, prior);
    H = post.Uhv(aTrue, eye(m_p));
    H = (H + H')/2;
    [~, gr] = post.Ug(aTrue);
    aMap = aTrue - H\gr;   % one Newton step
    s = sqrt(diag(inv(H)));
    inside = abs(aMap - aTrue) <= q*s;
    aMaps(:, k) = aMap; stds(:, k) = s;
    covVW(k) = mean(inside(vw)); covVS(k) = mean(inside(vs));
    medDev(k) = median(abs(aMap(vw) - aTrue(vw))./s(vw));
    medStd(k) = median(s(vw));
    relErr(k) = norm(aMap - aTrue)/norm(aTrue);
    fprintf(['gamma x %g, eta = %g: coverage VW %.0f %%, VS %.0f %%, median dev %.2f std, ' ...
        'median std VW %.2e, rel. err %.2f %%\n'], g, eta, 100*covVW(k), 100*covVS(k), medDev(k), ...
        medStd(k), 100*relErr(k));
end
T = table(cases(:, 1), cases(:, 2), covVW, covVS, medDev, medStd, relErr, 'VariableNames', ...
    {'gammaFactor', 'eta', 'coverageVW', 'coverageVS', 'medianDev', 'medianStdVW', 'relErr'});
disp(T)
save(fullfile(bayesDir, 'results', 'sensitivity_inverse_crime.mat'), 'T', 'cases', 'aMaps', 'stds', 'x');
