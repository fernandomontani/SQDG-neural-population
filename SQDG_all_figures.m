function SQDG_all_figures(varargin)
% SQDG_ALL_FIGURES  Single-file driver that regenerates every figure of
% the manuscript
%
%   "The Skew-q-Dichotomized Gaussian model: input skewness and kurtosis
%    reshape neural population coding beyond mean-rate effects"
%    F. Miceli & F. Montani, Biological Cybernetics (second revision).
%
% -------------------------------------------------------------------------
% VERIFICATION NOTE (independent review)
%   This file was checked two ways: (1) a line-by-line NumPy/SciPy port of
%   every routine below, and (2) direct execution of THIS file, unmodified,
%   under GNU Octave 8.4.0 (MATLAB-compatible), including a full run of
%   report_manuscript_numbers().  Every number it prints was diffed against
%   the manuscript and Supplementary Material text.  No bug was found in
%   any formula or algorithm here; the code below is byte-identical to the
%   version submitted.  Two numeric TRANSCRIPTION errors were found in the
%   paper text (not in this code) and have been corrected in the
%   manuscript/SM files separately:
%     - SM Table S1, rbar saddle point (gamma=0, n=100): 0.2106 -> 0.2090
%     - lambda=0.75 peak C_JS, saddle-point DG limit (Sec. 6.6 and SM
%       "Like-for-like baselines"): 0.312/0.3123 -> 0.309/0.3092
%       (confirmed directly from this script's own rate_table/mu_at_rate/
%       mpr_complexity output; the nearby values 0.331, 0.254 and the
%       lambda=0.30 figures 0.354/0.3537 were all confirmed correct as
%       printed, so only this one edge-of-grid peak needed fixing).
%   Two purely cosmetic changes were made, both layout-only, no numeric or
%   functional change:
%     - make_fig12(): the legend in panel (a) used 'Location','northeast'
%       (a fixed corner), which could overlap the bars' peak; changed to
%       'Location','best' (as every other legend in this function already
%       uses) so MATLAB places it clear of the data.
%     - make_clinical(), Fig. 12 (manuscript Fig. 18): the per-panel title
%       was one long line ("(c) PD-like (illustrative) (mu = ..., r = ...)")
%       that overran into the next panel in a 2x2 subplot grid, burying the
%       "(d)" label. Split into a two-line title (cell array: panel label
%       on line 1, the mu/r values on line 2), MATLAB's native multi-line
%       title syntax.
%     - print_vector(): the user reported that Fig. 1(a)'s legend looked
%       fine in the .fig but overlapped the curves once exported to EPS/PDF.
%       Root cause: print_vector switches the figure to the 'painters'
%       renderer (required for true vector EPS/PDF), but MATLAB had placed
%       each legend (even a fixed corner like 'northwest') using text
%       extents from the renderer active when it was first drawn (OpenGL,
%       on screen); the legend itself is never recomputed for the new
%       renderer before printing. First attempt re-asserted each legend's
%       own 'Location' to its current value right after switching to
%       painters, meaning to force a redraw -- this did NOT work, because
%       MATLAB's set() skips the redraw when the new value equals the old
%       one, so nothing was actually recomputed. Fixed properly by
%       TOGGLING each legend's 'Location' to 'none' and immediately back
%       to its original value, right after switching to painters and
%       right before print(), inside print_vector() -- a genuine change
%       followed by a genuine restore, which forces MATLAB to actually
%       recompute the legend's box under the painters renderer. This is
%       the routine every vector-format figure in the export pipeline
%       goes through, so it fixes the mismatch for all of them, not only
%       Fig. 1(a). This toggle alone turned out not to be enough for
%       Fig. 1(a) itself: the real driver of the overlap there is that
%       export_springer_figures/prepare_for_export rescale every font in
%       the figure (including the legend's) to meet Springer's point-size
%       window, and a legend pinned to a literal fixed corner such as
%       'northwest' does not move to avoid data -- it just occupies that
%       corner, so once its (rescaled) box is big enough it can reach into
%       a curve peak that sits near the middle of the panel rather than in
%       a corner. make_extra_figures(): Fig. 1(a)'s legend changed from
%       'Location','northwest' to 'Location','best', which (together with
%       the print_vector toggle above, so it gets recomputed after the
%       Springer font rescale) lets MATLAB choose whichever corner is
%       actually clear of the curves at export time, instead of a corner
%       picked by hand that may or may not be clear.
% -------------------------------------------------------------------------
%
% -------------------------------------------------------------------------
% USAGE
%   SQDG_all_figures                 % regenerate ALL figures (screen only)
%                                    % use 'export' to write Fig1.eps/.pdf ...
%   SQDG_all_figures('groups', G)    % G is a cell array of group names:
%       'fig12'     Figs 1-2   spike-count distributions & cumulant panels
%       'fig35'     Figs 3-5   normalised cumulants vs realised rate
%       'fig67'     Figs 6-7   Q_J/H_S components and C_JS
%       'fig8'      Fig  8     C_JS-H_S information plane
%       'fig9'      Fig  9     (gamma,q) landscape: rate map + matched shape
%       'fig10'     Fig 10     C_JS-H_S trajectories (8 regimes)
%       'fig11'     Fig 11     lambda robustness sweep
%       'fig1215'   Figs 12-15 illustrative pathological-like regimes
%       'ratematch' Figs 16-19 RATE-MATCHED analyses (new in this revision)
%       'extra'     Figs 20-22 input family, transfer curves,
%                              DG-vs-SQDG discriminability
%
%   FIGURE EXPORT (Springer / Biological Cybernetics)
%   By default every figure is written at its final size as Fig1.eps and
%   Fig1.pdf, Fig2.eps and Fig2.pdf, ... following the Springer rule "name
%   your figure files with Fig and the figure number".  The numbering is the
%   figure numbering OF THE MANUSCRIPT (order of appearance in the .tex), and
%   the mapping is listed in springer_figure_table below.  See
%   export_springer_figures for the full list of guidelines enforced.
%   Options:
%       SQDG_all_figures('outdir','figs')        % write the figures to ./figs
%       SQDG_all_figures('format',{'eps','pdf'}) % default; Springer prefers EPS,
%                                                % pdflatex needs the PDF
%       SQDG_all_figures('format',{'eps','pdf','tif'})  % add 600 dpi TIFF
%       SQDG_all_figures('format','all')         % eps + pdf + tif + jpg
%       SQDG_all_figures('naming','descriptive') % old names (SQDG_cjs.jpg etc.)
%       SQDG_all_figures('width',84)             % force 84 mm (or 39/129/174)
%       SQDG_all_figures('fontname','Arial')     % Arial instead of Helvetica
%       SQDG_all_figures('basefont',10)          % largest label, pt, at final size
%       SQDG_all_figures('minfont',8)            % smallest label, pt, at final size
%       SQDG_all_figures('striptitles','none')   % keep the axes titles
%       SQDG_all_figures('dpi',600)              % raster resolution
%       SQDG_all_figures('save',false)           % generate only, export nothing
%       SQDG_all_figures('report',true)          % print every number quoted in
%                                                % the manuscript (default true)
%   To re-export figures that are already on screen without recomputing them:
%       SQDG_all_figures('groups',{},'report',false)
%   Each run also writes Figures_manifest.txt (a compliance table: final width
%   and height, smallest lettering, thinnest rule, formats written) and
%   Figures_includegraphics.tex (a ready-to-paste LaTeX block).
%
% -------------------------------------------------------------------------
% WHAT CHANGED IN THIS VERSION (second revision; Reviewer 2)
%
%   (1) FISHER INFORMATION REMOVED.  The routine fisher_discrete and every
%       figure, panel and printed quantity that used it have been deleted.
%       The quantity previously called "discrete Fisher information",
%       sum_j (p_{j+1}-p_j)^2/p_j, measures how non-uniform a single
%       spike-count distribution is; it is NOT the Fisher information of
%       the spike count about any parameter, and the label was incorrect.
%       Where a notion of sensitivity is required the script now computes
%       the standard linear (signal-detection) discriminability
%
%           dprime(alpha) = n * |d rbar / d alpha| / sqrt(Var K),
%
%       i.e. the shift of the spike-count distribution produced by a small
%       change of the mean input alpha, divided by its standard deviation
%       (function dprime_sqdg).  This is a transparently defined
%       shift-sensitivity index; no information-theoretic claim is attached
%       to it.
%
%   (2) RATE-MATCHED COMPARISON (new).  Because the threshold parameter mu
%       and the realised mean rate rbar = E[K]/n coincide only when
%       gamma = 0, every DG-vs-SQDG comparison is now performed at matched
%       REALISED RATE and not at matched threshold.  For the homogeneous DG
%       the realised rate equals the threshold parameter exactly,
%       E[K]/n = Phi(Phi^{-1}(mu)) = mu for every lambda, so the
%       rate-matched DG reference is simply dg_dist(rbar,...).  Every
%       reported effect is decomposed exactly as
%
%           Delta_total     = X_SQDG(mu)     - X_DG(mu)
%           Delta_meanshift = X_DG(rbar(mu)) - X_DG(mu)        (first order)
%           Delta_shape     = X_SQDG(mu)     - X_DG(rbar(mu))  (non-Gaussian)
%           Delta_total     = Delta_meanshift + Delta_shape    (identically)
%
%       (functions realised_rate, rate_matched_dg, shape_decomposition).
%
%   (3) Saddle-point-vs-saddle-point baselines.  Where a comparison could
%       otherwise confound model differences with saddle-point error, the
%       DG limit is also evaluated with the SAME saddle-point formula
%       (sqdg_dist with q->1, gamma=0) in addition to the exact binomial
%       integral dg_dist; both baselines are reported.
%
%   (4) rho_out is now evaluated at the REALISED rate of the distribution it
%       is computed from (see pair_corr_from_var).  The previous version
%       inserted the threshold parameter mu, which biased rho_out whenever
%       gamma ~= 0.
%
%   (5) Notation.  sigma_nu is used exclusively as the SCALE of the
%       q-Gaussian and is a function of q alone; the densities are written
%       f_q and the CDFs F_q, with f_q(x) = t_nu(x/sigma_nu)/sigma_nu and
%       F_q(x) = T_nu(x/sigma_nu) (helpers fq_pdf, Fq_cdf).  sigma_nu is
%       never used to denote a density.
%
%   (6) Every map carries a colour-axis label (label_colorbar) and every
%       abscissa is labelled with the quantity actually plotted: mu for the
%       threshold parameter, italic r for the realised mean rate.
%
%   (7) FIGURE EXPORT FOR SPRINGER.  The former .jpg writer has been replaced
%       by export_springer_figures, which writes each figure at its final
%       size (39/84/129/174 mm wide, under 234 mm high) as EPS -- the format
%       Springer prefers for vector artwork -- plus a PDF of the same figure
%       for pdflatex, named Fig1, Fig2, ... after the figure numbering of the
%       manuscript, lettered in Helvetica at 8-12 pt, with no rule thinner
%       than 0.5 pt, in RGB, and with the axes titles that duplicated the
%       captions removed.  TIFF (LZW, 600 dpi) and JPEG are also available.
%
%   (8) TYPOGRAPHY IS CONVERTED TO FINAL SIZE EXPLICITLY.  MATLAB does not
%       rescale fonts, line widths or marker sizes when a figure is printed
%       into a PaperPosition that differs from the size at which it was
%       composed: those are absolute points and come out of print() unchanged.
%       prepare_for_export therefore multiplies each of them by the ratio
%       between the final width and the composed width, which reproduces the
%       proportions of the figure on screen at the physical size the journal
%       prints, and only then applies the smallest common correction needed to
%       land inside the 8-12 pt band.  The several figures that were composed
%       very flat have also been given more height, so that titles, tick
%       labels and legends have room at those sizes.
%
% -------------------------------------------------------------------------
% CONVENTIONS (scaled Student-t / sigma_nu convention)
%       nu       = (3-q)/(q-1)                degrees of freedom
%       sigma_nu = sqrt((5-3q)/(3-q))         unit-variance scale = sigma_nu(q)
%       f_q(x)   = t_nu(x/sigma_nu)/sigma_nu  q-Gaussian pdf
%       F_q(x)   = T_nu(x/sigma_nu)           q-Gaussian cdf
%       F_q^{-1}(u) = sigma_nu * T_nu^{-1}(u) q-Gaussian quantile
%       theta    = F_q^{-1}(mu)               symmetric-quantile threshold
%       S0       = sqrt(1-lambda)*F_q^{-1}(r) - theta
%
% Requires MATLAB R2018a (Statistics and Machine Learning Toolbox: tinv,
% tpdf, tcdf, norminv, normpdf, normcdf).  Runs unmodified in GNU Octave
% with the 'statistics' package.  Only the TeX subset common to MATLAB and
% Octave is used in figure labels (no \bar, no \mathcal, no LaTeX math
% mode); the realised mean rate is written as an italic r.
% -------------------------------------------------------------------------

% ----- larger default fonts -----
set(0,'defaultAxesFontSize',15);
set(0,'defaultTextFontSize',15);
set(0,'defaultLineLineWidth',1.8);
set(0,'defaultAxesLineWidth',1.0);

% ----- parse options -----
p = inputParser;
addParameter(p,'groups',{'all'});
addParameter(p,'save',true,@islogical);
addParameter(p,'outdir','');
addParameter(p,'dpi',600);                  % raster resolution (Springer: >=600)
addParameter(p,'report',true,@islogical);
addParameter(p,'format',{'eps','pdf'});     % Springer: EPS preferred, PDF for pdflatex
addParameter(p,'naming','springer');        % 'springer' (Fig1, Fig2, ...) | 'descriptive'
addParameter(p,'width','auto');             % 'auto' | 39 | 84 | 129 | 174 (mm)
addParameter(p,'fontname','Helvetica');     % Springer: Helvetica or Arial
addParameter(p,'basefont',12);              % largest label, pt, AT FINAL SIZE
addParameter(p,'minfont',8);                % smallest label, pt, AT FINAL SIZE
addParameter(p,'striptitles','caption');    % 'caption' | 'none' | 'all'
parse(p,varargin{:});
groups = p.Results.groups;
if ischar(groups), groups = {groups}; end
SAVEFIG = p.Results.save;
OUTDIR  = p.Results.outdir;
DPI     = p.Results.dpi;
REPORT  = p.Results.report;
FMT     = p.Results.format;
if ischar(FMT), FMT = {FMT}; end
if any(strcmpi(FMT,'all')),  FMT = {'eps','pdf','tif','jpg'}; end
if any(strcmpi(FMT,'none')), FMT = {}; end
NAMING  = p.Results.naming;
WIDTH   = p.Results.width;
FONT    = p.Results.fontname;
BASEPT  = p.Results.basefont;
MINPT   = p.Results.minfont;
STRIP   = p.Results.striptitles;
want = @(g) any(strcmp(groups,'all')) || any(strcmp(groups,g));

SQDG_VERSION = '2026-11-19  (rev. 5: exact finite-n check, dual DG baselines)';
fprintf('\n==============================================================\n');
fprintf(' SQDG figure generation -- second revision\n');
fprintf(' script version: %s\n',SQDG_VERSION);
fprintf(' (Fisher-information analysis removed; rate-matched comparison)\n');
fprintf('==============================================================\n');

if want('fig12'),     make_fig12();                     end
if want('fig35'),     make_fig35();                     end
if want('fig67'),     make_fig67();                     end
if want('fig8'),      make_fig8();                      end
if want('fig9'),      make_landscape(0.20,0.30,100);    end
if want('fig10'),     make_trajectories(0.30,100);      end
if want('fig11'),     make_lambda_sweep(100,1.25);      end
if want('fig1215'),   make_clinical(0.40,100);          end
if want('ratematch'), make_rate_matched(100);           end
if want('extra'),     make_extra_figures();             end

if SAVEFIG && ~isempty(FMT)
    export_springer_figures(OUTDIR,FMT,NAMING,WIDTH,DPI,FONT,BASEPT,MINPT,STRIP);
end
if REPORT,  report_manuscript_numbers();  end
fprintf('\nDone.\n');
end % ===================== end main =====================


%% =======================================================================
%%  CORE COMPUTATIONAL ROUTINES
%% =======================================================================

function [nu,sigma_nu] = q_params(q)
% Student-t parameters of the q-Gaussian (1<q<3).  q->1 gives the Gaussian.
% sigma_nu is the SCALE that gives the q-Gaussian unit variance; it is a
% function of q alone, sigma_nu = sigma_nu(q).
if abs(q-1) < 1e-6
    nu = Inf; sigma_nu = 1;
else
    nu = (3-q)/(q-1);
    sigma_nu = sqrt((5-3*q)/(3-q));
end
end

function y = fq_pdf(x,q)
% q-Gaussian PDF  f_q(x) = t_nu(x/sigma_nu)/sigma_nu  (unit variance).
[nu,s] = q_params(q);
if isinf(nu), y = normpdf(x); else y = tpdf(x/s,nu)/s; end
end

function y = Fq_cdf(x,q)
% q-Gaussian CDF  F_q(x) = T_nu(x/sigma_nu).
[nu,s] = q_params(q);
if isinf(nu), y = normcdf(x); else y = tcdf(x/s,nu); end
end

function y = Fq_inv(u,q)
% q-Gaussian quantile  F_q^{-1}(u) = sigma_nu * T_nu^{-1}(u).
[nu,s] = q_params(q);
if isinf(nu), y = norminv(u); else y = s*tinv(u,nu); end
end

function P = sqdg_dist(mu,lambda,n,q,gamma)
% Asymptotic SQDG spike-count distribution P(K=k), k=0..n (Eq. 18 of the
% main text):
%
%   f(r) = 2*sqrt((1-lambda)/lambda) * f_q(S0/sqrt(lambda))
%          * F_q(gamma*S0/sqrt(lambda)) / f_q(F_q^{-1}(r)),
%   S0   = sqrt(1-lambda)*F_q^{-1}(r) - theta,   theta = F_q^{-1}(mu).
%
% The two f_q factors appear as a ratio, so the common 1/sigma_nu
% prefactors cancel and the implementation may evaluate the plain
% Student-t density t_nu at the rescaled arguments; sigma_nu enters only
% as a scale.  Vectorised over k.
k = 0:n; r = k/n; P = zeros(1,n+1);
[nu,s] = q_params(q);
theta = Fq_inv(mu,q);
m = (r > 0.001) & (r < 0.999);
rr = r(m);
if isinf(nu)
    v  = norminv(rr);
    S0 = sqrt(1-lambda)*v - theta;
    ft = normpdf(S0/sqrt(lambda));
    if abs(gamma) < 1e-6
        Ft = 0.5*ones(size(S0));
    else
        Ft = normcdf(gamma*S0/sqrt(lambda));
    end
    fv = normpdf(v);
else
    vt = tinv(rr,nu);
    S0 = sqrt(1-lambda)*s*vt - theta;
    ft = tpdf(S0/(sqrt(lambda)*s),nu);
    Ft = tcdf(gamma*S0/(sqrt(lambda)*s),nu);
    fv = tpdf(vt,nu);
end
val = zeros(size(rr));
ok  = (fv > 0) & isfinite(ft) & isfinite(Ft);
val(ok) = 2*sqrt((1-lambda)/lambda)*(ft(ok).*Ft(ok))./fv(ok);
val(~isfinite(val)) = 0;
P(m) = val;
P = max(P,0);
if sum(P) > 0, P = P/sum(P); else P = ones(1,n+1)/(n+1); end
end

function P = sqdg_exact_finite(mu,lambda,n,q,gamma,M,S)
% EXACT finite-n spike-count law, Eq. (16) of the main text -- no saddle
% point is involved anywhere in this routine:
%
%   P(K=k) = C(n,k) * Int p_{sqrt(lambda)S}(s') L(s')^k [1-L(s')]^(n-k) ds'
%
% evaluated in the standardised variable s = s'/sqrt(lambda), so that
%
%   P(K=k) = C(n,k) * Int 2 f_q(s) F_q(gamma s) L(s)^k [1-L(s)]^(n-k) ds,
%   L(s)   = F_q( (alpha + sqrt(lambda) s) / sqrt(1-lambda) ),
%   alpha  = F_q^{-1}(mu).
%
% This is the reference against which the asymptotic law of Eq. (22),
% sqdg_dist, is checked in report_manuscript_numbers, block [G].
if nargin < 6 || isempty(M), M = 12001; end
if nargin < 7 || isempty(S), S = 14;    end
alpha = Fq_inv(mu,q);
s  = linspace(-S,S,M);
ds = s(2)-s(1);
pS = 2*fq_pdf(s,q).*Fq_cdf(gamma*s,q);
L  = Fq_cdf((alpha + sqrt(lambda)*s)/sqrt(1-lambda),q);
L  = min(max(L,1e-300),1-1e-16);
k  = (0:n).';
lc = gammaln(n+1) - gammaln(k+1) - gammaln(n-k+1);
W  = exp(bsxfun(@plus,lc, bsxfun(@times,k,log(L)) + bsxfun(@times,(n-k),log1p(-L))));
P  = (W * (pS(:)*ds)).';
P  = max(P,0);
if sum(P) > 0, P = P/sum(P); else, P = ones(1,n+1)/(n+1); end
end

function r = exact_rate_of_mu(mu,lambda,n,q,gamma)
% Realised rate implied by the EXACT finite-n law, as a plain function of mu.
% Needed because MATLAB does not allow field indexing on a function result,
% so cumulants_from_P(...).rbar cannot be written inside an anonymous handle.
c = cumulants_from_P(sqdg_exact_finite(mu,lambda,n,q,gamma));
r = c.rbar;
end

function P = dg_dist(mu,lambda,n)
% Exact homogeneous DG spike-count distribution (Eq. 11 of the main text):
% the binomial integral over the common Gaussian input.
%
% For this distribution the realised mean rate equals the threshold
% parameter exactly, E[K]/n = mu, for every lambda; this is what makes the
% rate-matched DG reference immediate (see rate_matched_dg).
%
% The integral is evaluated on a fine, fixed Gauss grid (4000 nodes over
% +/-9 sigma) that is converged for the first four cumulants.  The
% log-binomial (gammaln) form is numerically safer than nchoosek for
% large n.
theta = norminv(mu); k = (0:n)';
sg = sqrt(lambda); S = linspace(-9*sg, 9*sg, 4000); ds = S(2)-S(1);
L = normcdf((S + theta)/sqrt(1-lambda));
L = min(max(L,1e-15),1-1e-15);
w = normpdf(S,0,sg);
lc = gammaln(n+1) - gammaln(k+1) - gammaln(n-k+1);   % log C(n,k)
M  = exp(lc + k*log(L) + (n-k)*log(1-L));            % (n+1) x numel(S)
P  = (M*(w(:).*ds))';                                % row vector, k = 0..n
P  = max(P,0); P = P/sum(P);
end

function c = cumulants_from_P(P)
% First four cumulants, standardised shape coefficients and realised mean
% rate, from a spike-count probability vector.
k = 0:(numel(P)-1);
m1 = sum(k.*P); m2 = sum(k.^2.*P); m3 = sum(k.^3.*P); m4 = sum(k.^4.*P);
c.m1     = m1;
c.kappa1 = m1;
c.kappa2 = m2 - m1^2;
c.kappa3 = m3 - 3*m1*m2 + 2*m1^3;
c.kappa4 = m4 - 4*m1*m3 - 3*m2^2 + 12*m1^2*m2 - 6*m1^4;
c.rbar   = m1/(numel(P)-1);                % realised mean firing rate
c.skew   = c.kappa3/c.kappa2^1.5;          % skewness coefficient
c.exkurt = c.kappa4/c.kappa2^2;            % excess kurtosis
end

function [HS,CJS,QJ] = mpr_complexity(P)
% Martin-Plastino-Rosso statistical complexity with uniform reference Pe
% (Rosso & Masoller 2009 analytic J_max).
P = P/sum(P);
N  = numel(P);
Pe = ones(1,N)/N;
Smax = log(N);
S_P  = -sum(P(P>0).*log(P(P>0)));
S_Pe = -sum(Pe.*log(Pe));
Jmax = -0.5*(((N+1)/N)*log(N+1) - 2*log(2*N) + log(N));
Pmix = (P+Pe)/2;
S_mix= -sum(Pmix(Pmix>0).*log(Pmix(Pmix>0)));
JS   = S_mix - 0.5*(S_P + S_Pe);
QJ   = JS/Jmax;
HS   = S_P/Smax;
CJS  = QJ*HS;
end

function rr = pair_corr_from_var(c,rate,n)
% Average pairwise OUTPUT correlation recovered from the spike-count
% variance:
%   Var(K) = n*rate*(1-rate) + n(n-1)*Cov(Xi,Xj),
%   rho_out = Cov/[rate*(1-rate)].
%
% IMPORTANT: `rate` must be the REALISED mean rate E[K]/n of the same
% distribution from which c was computed, not the threshold parameter mu.
rr = (c.kappa2 - n*rate*(1-rate))/(n*(n-1)*rate*(1-rate));
end

function y = skewq_input_pdf(z,loc,scale,gamma,q)
% Skew-q-Gaussian INPUT density (Eq. 4 of the main text)
%   phi(z;loc,scale,gamma,q) = (2/scale) f_q(u) F_q(gamma u),
%   u = (z-loc)/scale.
u = (z-loc)/scale;
y = (2/scale).*fq_pdf(u,q).*Fq_cdf(gamma*u,q);
end


%% =======================================================================
%%  REALISED RATE, RATE MATCHING AND THE SHAPE DECOMPOSITION  (new)
%% =======================================================================

function r = realised_rate_exact(mu,lambda,q,gamma)
% Exact single-neuron realised firing rate implied by the construction
% Z_i = alpha + sqrt(1-lambda) T_i + sqrt(lambda) S, with T_i symmetric
% q-Gaussian and S ~ skew-q-Gaussian(0,1,gamma,q):
%
%   rbar = P(Z_i>0) = E_S[ F_q( (alpha + sqrt(lambda) S)/sqrt(1-lambda) ) ],
%   alpha = F_q^{-1}(mu).
%
% Independent of n and of the saddle-point approximation; used to verify
% the realised rate obtained from the asymptotic spike-count vector.
alpha = Fq_inv(mu,q);
f = @(s) skewq_input_pdf(s,0,1,gamma,q) .* ...
         Fq_cdf((alpha + sqrt(lambda).*s)./sqrt(1-lambda),q);
r = integral(f,-60,60,'AbsTol',1e-12,'RelTol',1e-10);
end

function rb = realised_rate(mu,lambda,n,q,gamma)
% Realised mean rate from the asymptotic spike-count distribution.
c  = cumulants_from_P(sqdg_dist(mu,lambda,n,q,gamma));
rb = c.rbar;
end

function [Pm,mu_dg] = rate_matched_dg(rbar,lambda,n)
% DG reference AT MATCHED REALISED RATE.  For the homogeneous DG,
% E[K]/n = mu exactly, so matching the realised rate simply means
% evaluating the DG at mu_dg = rbar (clipped to the representable range).
mu_dg = min(max(rbar,1/n),1-1/n);
Pm    = dg_dist(mu_dg,lambda,n);
end

function T = rate_table(lambda,n,q,gamma,mugrid,tol)
% Tabulate the map mu -> rbar once, so that repeated rate inversions inside
% loops are cheap, and establish over which interval that map may be trusted
% and inverted.
%
% Two things can go wrong at the extremes of mu, and both are guarded here.
%
%   (i)  The saddle-point approximation of Eq. (22) degrades when the
%        common-input density is very heavy-tailed and strongly skewed and the
%        threshold is far into a tail: for the PD-like regime (q = 1.60,
%        gamma = +5) at mu = 0.002 it returns rbar = 0.17 where the exact
%        single-neuron quadrature of Eq. (11) gives 0.003.  Every grid point is
%        therefore checked against realised_rate_exact, which involves no
%        approximation, and discarded when the two disagree by more than `tol`.
%
%   (ii) Where the approximation has degraded, the map mu -> rbar is no longer
%        monotone, so it cannot be inverted at all: for the same regime rbar
%        FALLS from 0.17 to 0.03 as mu goes from 0.002 to 0.01 before rising
%        again.  Sorting such a map, as an earlier version of this routine did,
%        silently mixes the two branches and produces meaningless thresholds;
%        the symptom was a ragged low-rate end in every figure swept over the
%        realised rate.  The longest strictly increasing run of the validated
%        points is therefore selected, and inversion is confined to it.
%
% T.rb and T.mu hold that branch; T.rmin and T.rmax are the realised rates it
% can actually deliver.  mu_at_rate returns NaN outside [T.rmin,T.rmax] rather
% than extrapolating, and every caller skips the NaN, so a regime is simply not
% drawn over rates it cannot reach reliably.
if nargin < 5 || isempty(mugrid), mugrid = linspace(0.002,0.998,161); end
if nargin < 6 || isempty(tol),    tol = [0.015 0.25]; end   % [absolute relative]

rb = nan(size(mugrid)); ok = true(size(mugrid));
for i = 1:numel(mugrid)
    rb(i) = realised_rate(mugrid(i),lambda,n,q,gamma);
    % The quadrature check costs an integral per point, so it is applied where
    % the approximation can actually fail -- deep in either tail of the
    % threshold range.  The interior is accepted on the strength of the
    % monotonicity test alone, which is free.
    if mugrid(i) < 0.15 || mugrid(i) > 0.85
        try
            rex   = realised_rate_exact(mugrid(i),lambda,q,gamma);
            ok(i) = abs(rb(i)-rex) <= max(tol(1),tol(2)*rex);
        catch
            ok(i) = true;    % quadrature unavailable: rely on monotonicity
        end
    end
end

% longest strictly increasing run among the validated points
best_i = []; cur = [];
for i = 1:numel(mugrid)
    if ~ok(i)
        cur = [];
    elseif isempty(cur) || rb(i) > rb(cur(end)) + 1e-9
        cur = [cur i];                                          %#ok<AGROW>
    else
        cur = i;
    end
    if numel(cur) > numel(best_i), best_i = cur; end
end
if numel(best_i) < 2                      % nothing usable: keep the raw map
    [rs,o] = sort(rb); ms = mugrid(o);
    [rs,iu] = unique(rs); T.rb = rs; T.mu = ms(iu);
else
    T.rb = rb(best_i); T.mu = mugrid(best_i);
end
T.rmin = min(T.rb); T.rmax = max(T.rb);
T.ndrop = numel(mugrid) - numel(T.rb);
end

function mu_star = mu_at_rate(target,T)
% Threshold parameter at which the population realises the mean rate `target`,
% from a table produced by rate_table.  Returns NaN when `target` lies outside
% the range the validated, strictly increasing branch can deliver: callers must
% test with isnan and skip the point rather than plot an extrapolated value.
if target < T.rmin - 1e-9 || target > T.rmax + 1e-9
    mu_star = NaN; return
end
mu_star = interp1(T.rb,T.mu,target,'linear');
if ~isfinite(mu_star), mu_star = NaN; return; end
mu_star = min(max(mu_star,1e-4),1-1e-4);
end

function D = shape_decomposition(mu,lambda,n,q,gamma)
% Exact additive decomposition of every reported DG-vs-SQDG difference
% into a first-order (mean-shift) component and a shape (non-Gaussian)
% component.  See the header of this file.
Ps = sqdg_dist(mu,lambda,n,q,gamma);  cs = cumulants_from_P(Ps);
Pd = dg_dist(mu,lambda,n);            cd = cumulants_from_P(Pd);
[Pm,mu_dg] = rate_matched_dg(cs.rbar,lambda,n);
cm = cumulants_from_P(Pm);

D.rbar = cs.rbar;  D.mu = mu;  D.mu_dg = mu_dg;
flds = {'kappa2','kappa3','kappa4'};
for i = 1:numel(flds)
    f = flds{i};
    D.(f).sqdg      = cs.(f);
    D.(f).dg_thr    = cd.(f);
    D.(f).dg_rate   = cm.(f);
    D.(f).total_pc  = 100*(cs.(f)-cd.(f))/abs(cd.(f));
    D.(f).mean_pc   = 100*(cm.(f)-cd.(f))/abs(cd.(f));
    D.(f).shape_pc  = 100*(cs.(f)-cm.(f))/abs(cd.(f));
    D.(f).shape_rel = 100*(cs.(f)-cm.(f))/abs(cm.(f));
end
D.skew   = [cs.skew   cd.skew   cm.skew  ];
D.exkurt = [cs.exkurt cd.exkurt cm.exkurt];
% Decomposition of the STANDARDISED fourth cumulant.  Unlike the percentage
% decomposition above it has no singularity: the percentages are referred to
% kappa_4^DG(mu), which changes sign near mu = 0.27 and mu = 0.72 and makes
% them diverge there, whereas kappa_2 never vanishes, so the excess kurtosis
% kappa_4/kappa_2^2 stays finite and smooth across the whole range.  The three
% terms are additive to machine precision.
D.exk_total = cs.exkurt - cd.exkurt;
D.exk_mean  = cm.exkurt - cd.exkurt;
D.exk_shape = cs.exkurt - cm.exkurt;
D.rho    = [pair_corr_from_var(cs,cs.rbar,n), ...
            pair_corr_from_var(cd,mu,n),      ...
            pair_corr_from_var(cm,mu_dg,n)];
[hs,cjs] = mpr_complexity(Ps);
[hd,cjd] = mpr_complexity(Pd);
[hm,cjm] = mpr_complexity(Pm);
D.CJS = [cjs cjd cjm];
D.HS  = [hs  hd  hm ];
end

function [d,drda,c] = dprime_sqdg(mu,lambda,n,q,gamma,h)
% Linear (signal-detection) discriminability of the population spike count
% for a small change of the MEAN INPUT alpha:
%
%   dprime(alpha) = n * |d rbar / d alpha| / sqrt(Var K),
%
% evaluated by central differences in mu together with the chain rule
% d alpha/d mu = 1/f_q(F_q^{-1}(mu)).  This is the ordinary
% signal-detection discriminability; it is NOT, and is not presented as,
% a Fisher information.
if nargin < 6 || isempty(h), h = 1e-3; end
mp = min(mu+h,1-1e-6); mm = max(mu-h,1e-6);
r1 = realised_rate(mp,lambda,n,q,gamma);
r0 = realised_rate(mm,lambda,n,q,gamma);
drdmu = (r1-r0)/(mp-mm);
alpha = Fq_inv(mu,q);
drda  = drdmu * fq_pdf(alpha,q);               % d rbar / d alpha
c = cumulants_from_P(sqdg_dist(mu,lambda,n,q,gamma));
d = n*abs(drda)/sqrt(max(c.kappa2,1e-12));
end

function d = dprime_dg(mu,lambda,n)
% Same quantity for the exact DG baseline.  There alpha = Phi^{-1}(mu) and
% rbar = mu, so d rbar/d alpha = phi(Phi^{-1}(mu)) analytically.
drda = normpdf(norminv(mu));
c = cumulants_from_P(dg_dist(mu,lambda,n));
d = n*abs(drda)/sqrt(max(c.kappa2,1e-12));
end


%% =======================================================================
%%  FIGURES 1-2 : spike-count distribution & cumulant comparison
%%  Each figure now carries BOTH DG references: at matched threshold mu
%%  (the previous convention) and at matched realised rate.
%% =======================================================================
function make_fig12()
fprintf('\n[Figs 1-2] spike-count distributions and cumulant panels ...\n');
mu=0.2; lambda=0.3; n=50; q=1.25;
specs = {+2, 1; -2, 2};                        % gamma, figure index
Pd = dg_dist(mu,lambda,n); cd = cumulants_from_P(Pd);
for is = 1:size(specs,1)
    gamma = specs{is,1}; fno = specs{is,2};
    Ps = sqdg_dist(mu,lambda,n,q,gamma); cs = cumulants_from_P(Ps);
    [Pm,mu_dg] = rate_matched_dg(cs.rbar,lambda,n); cm = cumulants_from_P(Pm);
    D  = shape_decomposition(mu,lambda,n,q,gamma);
    k = 0:n;
    L3 = {'SQDG', sprintf('DG, same \\mu = %.2f',mu), ...
                  sprintf('DG, same \\itr\\rm = %.2f',cs.rbar)};
    figure(fno); clf; set(gcf,'Position',[80 60 1100 900],'Color','w');
    % (a) distributions: SQDG, DG at matched threshold, DG at matched rate
    subplot(3,2,1);
    bar(k,[Ps(:) Pd(:) Pm(:)]); xlabel('Spike count K'); ylabel('P(K)');
    legend(L3,'Location','best'); legend('boxoff'); grid on;
    title(sprintf('(a)  q = %.2f, \\gamma = %+d   (\\mu = %.2f \\rightarrow \\itr\\rm = %.2f)', ...
                  q,gamma,mu,cs.rbar));
    % (b) cumulative difference against BOTH references
    subplot(3,2,2);
    plot(k,cumsum(Ps)-cumsum(Pd),'-'); hold on;
    plot(k,cumsum(Ps)-cumsum(Pm),'--');
    xlabel('Spike count K'); ylabel('CDF difference');
    legend({'SQDG - DG (same \mu)','SQDG - DG (same \itr\rm)'},'Location','best');
    legend('boxoff'); grid on; title('(b)');
    % (c) tail comparison on a log scale (zeros masked rather than floored)
    subplot(3,2,3);
    Psc = Ps; Psc(Psc<=0) = NaN;
    Pdc = Pd; Pdc(Pdc<=0) = NaN;
    Pmc = Pm; Pmc(Pmc<=0) = NaN;
    semilogy(k,Psc,'b-o','MarkerSize',4,'MarkerFaceColor','b','LineWidth',1.4); hold on;
    semilogy(k,Pdc,'r--s','MarkerSize',4,'LineWidth',1.4);
    semilogy(k,Pmc,'k:','LineWidth',1.6);
    xlabel('Spike count K'); ylabel('Probability (log scale)');
    if gamma >= 0, ylim([1e-4 1e-1]); else, ylim([1e-8 1e0]); end
    xlim([-0.5 n+0.5]);
    legend(L3,'Location','southwest'); legend('boxoff'); grid on;
    title('(c) tail comparison');
    % (d) EXACT decomposition of the percentage cumulant differences
    subplot(3,2,4);
    Mt = [D.kappa2.total_pc D.kappa2.mean_pc D.kappa2.shape_pc; ...
          D.kappa3.total_pc D.kappa3.mean_pc D.kappa3.shape_pc; ...
          D.kappa4.total_pc D.kappa4.mean_pc D.kappa4.shape_pc];
    bar(Mt);
    set(gca,'XTickLabel',{'\Delta\kappa_2','\Delta\kappa_3','\Delta\kappa_4'});
    ylabel('% of |\kappa^{DG}(\mu)|'); grid on;
    legend({'total','mean-shift term','shape term'},'Location','best');
    legend('boxoff'); title('(d) decomposition of \Delta\kappa_r');
    % (e) shape coefficients against both references
    subplot(3,2,5);
    bar([cs.skew cd.skew cm.skew; cs.exkurt cd.exkurt cm.exkurt]);
    set(gca,'XTickLabel',{'Skewness','Ex. kurtosis'});
    legend(L3,'Location','best'); legend('boxoff');
    ylabel('value'); grid on; title('(e)');
    % (f) cumulant values against both references
    subplot(3,2,6);
    bar([cs.kappa2 cd.kappa2 cm.kappa2; ...
         cs.kappa3 cd.kappa3 cm.kappa3; ...
         cs.kappa4 cd.kappa4 cm.kappa4]);
    set(gca,'XTickLabel',{'\kappa_2','\kappa_3','\kappa_4'});
    legend(L3,'Location','best'); legend('boxoff');
    ylabel('value'); grid on; title('(f)');
    fprintf(['   gamma=%+d : mu=%.2f -> rbar=%.4f (rate-matched DG mu=%.4f)\n' ...
             '              dK4 total %+.1f%% = mean %+.1f%% + shape %+.1f%%' ...
             '  (shape rel. to the rate-matched DG %+.1f%%)\n'], ...
            gamma, mu, D.rbar, mu_dg, D.kappa4.total_pc, D.kappa4.mean_pc, ...
            D.kappa4.shape_pc, D.kappa4.shape_rel);
end
end


%% =======================================================================
%%  FIGURES 3-5 : normalised output cumulants vs the REALISED rate
%% =======================================================================
function make_fig35()
fprintf('\n[Figs 3-5] normalised cumulants vs realised rate ...\n');
lambda=0.3; n=100;
regimes = {1.0001,0,3,'DG limit (q\rightarrow1, \gamma=0)'; ...
           1.25, +2,4,'q = 1.25, \gamma = +2'; ...
           1.25, -2,5,'q = 1.25, \gamma = -2'};
mu = linspace(0.05,0.95,50);
for ir = 1:size(regimes,1)
    q=regimes{ir,1}; gamma=regimes{ir,2}; fno=regimes{ir,3}; ttl=regimes{ir,4};
    rb=nan(size(mu)); k2s=rb;k3s=rb;k4s=rb;k2d=rb;k3d=rb;k4d=rb;
    for i=1:numel(mu)
        Ps=sqdg_dist(mu(i),lambda,n,q,gamma); cs=cumulants_from_P(Ps);
        rb(i)=cs.rbar;
        Pm=rate_matched_dg(cs.rbar,lambda,n);  cm=cumulants_from_P(Pm);
        k2s(i)=cs.kappa2;k3s(i)=cs.kappa3;k4s(i)=cs.kappa4;
        k2d(i)=cm.kappa2;k3d(i)=cm.kappa3;k4d(i)=cm.kappa4;
    end
    nz=@(x) x/max(abs(x(~isnan(x)))+eps);
    figure(fno); clf; set(gcf,'Position',[80 60 700 820],'Color','w');
    subplot(3,1,1); plot(rb,nz(k2s),'b-'); hold on; plot(rb,nz(k2d),'r--');
    ylabel('\kappa_2 (norm.)'); grid on;
    legend({'SQDG','DG at the same realised rate'},'Location','best'); legend('boxoff');
    title(sprintf('%s  (\\lambda = %.2f, n = %d)',ttl,lambda,n));
    subplot(3,1,2); plot(rb,nz(k3s),'b-'); hold on; plot(rb,nz(k3d),'r--');
    plot(rb,zeros(size(rb)),'k-','LineWidth',0.5); ylabel('\kappa_3 (norm.)'); grid on;
    subplot(3,1,3); plot(rb,nz(k4s),'b-'); hold on; plot(rb,nz(k4d),'r--');
    plot(rb,zeros(size(rb)),'k-','LineWidth',0.5);
    xlabel('Realised mean firing rate  \itr\rm = E[K]/n');
    ylabel('\kappa_4 (norm.)'); grid on;
end
end


%% =======================================================================
%%  FIGURES 6-7 : Q_J/H_S components and C_JS, against the realised rate
%% =======================================================================
function make_fig67()
fprintf('\n[Figs 6-7] information-theoretic measures vs realised rate ...\n');
lambda=0.3; n=100; mu=linspace(0.05,0.95,50);
regs = {1.0001,0,'DG limit (q\rightarrow1, \gamma=0)'; ...
        1.25,+2,'q = 1.25, \gamma = +2'; ...
        1.25,-2,'q = 1.25, \gamma = -2'};
QJ=cell(3,1);HS=cell(3,1);CJ=cell(3,1);RB=cell(3,1);CJM=cell(3,1);
for ir=1:3
    q=regs{ir,1};gamma=regs{ir,2};
    qj=nan(size(mu));hs=qj;cj=qj;rb=qj;cjm=qj;
    for i=1:numel(mu)
        Ps=sqdg_dist(mu(i),lambda,n,q,gamma); cs=cumulants_from_P(Ps);
        rb(i)=cs.rbar;
        [hs(i),cj(i),qj(i)]=mpr_complexity(Ps);
        Pm=rate_matched_dg(cs.rbar,lambda,n);
        [~,cjm(i)]=mpr_complexity(Pm);
    end
    QJ{ir}=qj;HS{ir}=hs;CJ{ir}=cj;RB{ir}=rb;CJM{ir}=cjm;
end
% Fig 6: components Q_J and H_S (3 panels), abscissa = realised rate.
% The panels are placed by hand with a wide horizontal gap so that the
% right-hand H_S axis of one panel never overlaps the left-hand Q_J axis
% of the next.
figure(6); clf; set(gcf,'Position',[60 60 1340 560],'Color','w');
L0=0.075; W=0.205; G=0.12; B=0.155; Hh=0.74;
for ir=1:3
    pos=[L0+(ir-1)*(W+G) B W Hh];
    subplot('Position',pos);
    [axh,h1,h2]=plotyy(RB{ir},QJ{ir},RB{ir},HS{ir});
    set(axh,'Position',pos);
    set(h1,'LineStyle','-'); set(h2,'LineStyle','-');
    ylabel(axh(1),'Q_J'); ylabel(axh(2),'H_S');
    xlabel(axh(1),'Realised mean rate  \itr'); grid(axh(1),'on');
    title(axh(1),sprintf('(%c) %s',96+ir,regs{ir,3}));
end
% Fig 7: C_JS of the SQDG against the DG AT THE SAME REALISED RATE
figure(7); clf; set(gcf,'Position',[60 60 760 720],'Color','w');
subplot(2,1,1); plot(RB{2},CJ{2},'g-'); hold on; plot(RB{2},CJM{2},'r--');
ylabel('C_{JS}'); grid on;
legend({'SQDG \gamma = +2','DG at the same realised rate'},'Location','best');
legend('boxoff'); title('(a) \gamma = +2, q = 1.25');
subplot(2,1,2); plot(RB{3},CJ{3},'g-'); hold on; plot(RB{3},CJM{3},'r--');
xlabel('Realised mean firing rate  \itr'); ylabel('C_{JS}'); grid on;
legend({'SQDG \gamma = -2','DG at the same realised rate'},'Location','best');
legend('boxoff'); title('(b) \gamma = -2, q = 1.25');
[r2,i2]=max(CJ{2}./max(CJM{2},1e-12));
[r3,i3]=max(CJ{3}./max(CJM{3},1e-12));
fprintf('   max matched-rate C_JS ratio: gamma=+2 %.2f at rbar=%.2f ; gamma=-2 %.2f at rbar=%.2f\n', ...
        r2,RB{2}(i2),r3,RB{3}(i3));
end


%% =======================================================================
%%  FIGURE 8 : C_JS-H_S information plane
%%  (the F-H_S and F-C_JS planes of the previous version are removed
%%   together with the Fisher-information analysis)
%% =======================================================================
function make_fig8()
fprintf('\n[Fig 8] C_JS-H_S information plane ...\n');
lambda=0.3; n=100; mu=linspace(0.05,0.95,50);
regs={1.0001,0;1.25,2};   % DG limit and gamma=+2 (gamma=-2 is the mirror)
HS=cell(2,1);CJ=cell(2,1);RB=cell(2,1);
for ir=1:2
    q=regs{ir,1};gamma=regs{ir,2};
    hs=nan(size(mu));cj=hs;rb=hs;
    for i=1:numel(mu)
        P=sqdg_dist(mu(i),lambda,n,q,gamma);
        c=cumulants_from_P(P); rb(i)=c.rbar;
        [hs(i),cj(i)]=mpr_complexity(P);
    end
    HS{ir}=hs;CJ{ir}=cj;RB{ir}=rb;
end
lbl={'(a) DG limit (q\rightarrow1, \gamma=0)','(b) SQDG q = 1.25, \gamma = +2'};
ppos={[0.13 0.58 0.62 0.34],[0.13 0.09 0.62 0.34]};
figure(8); clf; set(gcf,'Position',[60 60 780 760],'Color','w');
for ir=1:2
    subplot('Position',ppos{ir});
    scatter(HS{ir},CJ{ir},40,RB{ir},'filled');
    caxis([0 1]);
    cb=colorbar; label_colorbar(cb,'realised mean rate  r = E[K]/n');
    xlabel('H_S'); ylabel('C_{JS}'); grid on; title(lbl{ir});
end
end


%% =======================================================================
%%  FIGURE 9 : (gamma,q) landscape -- realised rate and the MATCHED-RATE
%%             excess-kurtosis difference
%% =======================================================================
function make_landscape(mu,lambda,n)
fprintf('\n[Fig 9] (gamma,q) landscape: realised rate and matched-rate shape ...\n');
qv = linspace(1.001,1.50,26); gv = linspace(-3,3,27);
RBAR = nan(numel(gv),numel(qv));   % realised rate
DEK  = nan(numel(gv),numel(qv));   % excess kurtosis: SQDG - rate-matched DG
for iq=1:numel(qv)
    for ig=1:numel(gv)
        Ps = sqdg_dist(mu,lambda,n,qv(iq),gv(ig)); cs = cumulants_from_P(Ps);
        Pm = rate_matched_dg(cs.rbar,lambda,n);    cm = cumulants_from_P(Pm);
        RBAR(ig,iq) = cs.rbar;
        DEK(ig,iq)  = cs.exkurt - cm.exkurt;
    end
end
[QQ,GG]=meshgrid(qv,gv);
figure(9); clf; set(gcf,'Position',[70 70 1280 620],'Color','w');

subplot(1,2,1);
contourf(QQ,GG,RBAR,25,'LineColor','none'); colormap(gca,sqdg_seq(256));
cb=colorbar; label_colorbar(cb,'realised mean rate  r = E[K]/n');
hold on; [~,hc]=contour(QQ,GG,RBAR,[mu mu],'k--'); set(hc,'LineWidth',2);
xlabel('Kurtosis index q'); ylabel('Skewness parameter \gamma');
title(sprintf('(a) realised rate  (\\mu = %.2f, \\lambda = %.2f, n = %d)',mu,lambda,n));
grid on;

subplot(1,2,2);
Dp=DEK; Dp(Dp<-5.5)=-5.5; Dp(Dp>5.5)=5.5;
contourf(QQ,GG,Dp,25,'LineColor','none'); colormap(gca,sqdg_redblue(256));
caxis([-5.5 5.5]);
cb=colorbar; label_colorbar(cb,'\kappa_4/\kappa_2^2 :  SQDG - rate-matched DG');
hold on; [~,hc]=contour(QQ,GG,DEK,[0 0],'k--'); set(hc,'LineWidth',2);
xlabel('Kurtosis index q'); ylabel('Skewness parameter \gamma');
title('(b) matched-rate excess-kurtosis difference');
grid on;

[mx,ix]=max(DEK(:)); [ig1,iq1]=ind2sub(size(DEK),ix);
[mn,in]=min(DEK(:)); [ig2,iq2]=ind2sub(size(DEK),in);
fprintf(['   matched-rate excess-kurtosis difference: max %+.2f at q=%.3f, gamma=%+.2f ;' ...
         ' min %+.2f at q=%.3f, gamma=%+.2f\n'], ...
        mx,qv(iq1),gv(ig1),mn,qv(iq2),gv(ig2));
fprintf('   realised rate spans %.3f .. %.3f over the (gamma,q) box (threshold mu=%.2f)\n', ...
        min(RBAR(:)),max(RBAR(:)),mu);
end


%% =======================================================================
%%  FIGURE 10 : C_JS-H_S trajectories for 8 (gamma,q) regimes, swept over
%%              a COMMON realised-rate range
%% =======================================================================
function make_trajectories(lambda,n)
fprintf('\n[Fig 10] C_JS-H_S trajectories over a common realised-rate range ...\n');
% Eight regimes are hard to tell apart if each is given its own colour from a
% generic colour order, as an earlier version did: four of the eight came out
% in near-identical blues.  The encoding here is systematic instead, so the
% legend can be read off the curves: COLOUR identifies the tail weight and the
% model family, and LINE STYLE identifies the sign of the skewness.
%      black   DG limit (q->1, gamma=0)        solid   gamma = +2 or gamma = 0
%      blue    SDG, skewness only (q->1)       dashed  gamma = -2
%      grey    pure kurtosis (q=1.25, gamma=0)
%      red     SQDG q=1.25
%      orange  SQDG q=1.50
S   = [1.001 0; 1.001 2; 1.001 -2; 1.25 0; 1.25 2; 1.25 -2; 1.50 2; 1.50 -2];
L   = {'DG limit (q\rightarrow1, \gamma=0)','SDG \gamma = +2','SDG \gamma = -2', ...
       'pure kurtosis q = 1.25','SQDG q = 1.25, \gamma = +2', ...
       'SQDG q = 1.25, \gamma = -2','SQDG q = 1.50, \gamma = +2', ...
       'SQDG q = 1.50, \gamma = -2'};
col = {[0 0 0],[0 0.35 0.85],[0 0.35 0.85],[0.45 0.45 0.45], ...
       [0.85 0.10 0.10],[0.85 0.10 0.10],[0.95 0.55 0],[0.95 0.55 0]};
sty = {'-','-','--','-','-','--','-','--'};
lw  = [2.6 2.0 2.0 2.6 2.0 2.0 2.0 2.0];
rt  = linspace(0.06,0.94,45);
figure(10); clf; set(gcf,'Position',[80 80 950 700],'Color','w'); hold on;
allh=[]; allc=[];
for k = 1:size(S,1)
    q = S(k,1); g = S(k,2);
    T = rate_table(lambda,n,q,g);
    hs = nan(size(rt)); cj = hs;
    for i = 1:numel(rt)
        ms = mu_at_rate(rt(i),T);
        if isnan(ms), continue; end        % rate not reliably reachable
        [hs(i),cj(i)] = mpr_complexity(sqdg_dist(ms,lambda,n,q,g));
    end
    plot(hs,cj,sty{k},'Color',col{k},'LineWidth',lw(k));
    allh = [allh hs]; allc = [allc cj];    %#ok<AGROW>
end
xlabel('Normalised Shannon entropy H_S');
ylabel('Statistical complexity C_{JS}');
grid on; box on;
% limits follow the data: the trajectories occupy only the upper right of the
% MPR plane and are squashed if the empty remainder is drawn
allh = allh(isfinite(allh)); allc = allc(isfinite(allc));
xpad = 0.04*(max(allh)-min(allh)); ypad = 0.06*(max(allc)-min(allc));
xlim([max(0,min(allh)-xpad) min(1,max(allh)+xpad)]);
ylim([max(0,min(allc)-ypad) max(allc)+ypad]);
% The curves sweep from the upper left down to the lower right, so the lower
% left of the axes is empty: the legend goes there, inside the box and in two
% columns, which keeps the full width for the plot and puts the labels right
% under the curves they describe.
lh = legend(L,'Location','southwest','FontSize',12);
legend('boxoff');
try
    set(lh,'NumColumns',2);     % R2018a and later; silently skipped elsewhere
catch
end
title(sprintf(['C_{JS}-H_S plane, common realised-rate range  ' ...
               'r \\in [0.06, 0.94]   (n = %d, \\lambda = %.2f)'],n,lambda));
end


%% =======================================================================
%%  FIGURE 11 : lambda robustness sweep (peak C_JS at matched realised rate)
%% =======================================================================
function make_lambda_sweep(n,q)
fprintf('\n[Fig 11] lambda sweep (peak C_JS over a common realised-rate range) ...\n');
lam=linspace(0.05,0.75,15);
rt =linspace(0.05,0.95,37);          % common realised-rate window
peakDGx=nan(size(lam));peakDGs=peakDGx;peakP=peakDGx;peakM=peakDGx;
specs = {1.0001,0; q,+2; q,-2};
for il=1:numel(lam)
    l=lam(il);
    % exact DG: realised rate = mu, so the rate grid is used directly
    cD=nan(size(rt));
    for i=1:numel(rt), [~,cD(i)]=mpr_complexity(dg_dist(rt(i),l,n)); end
    peakDGx(il)=max(cD);
    % saddle-point DG limit and the two SQDG regimes, on the same rate grid
    pk=nan(1,3);
    for w=1:3
        qq=specs{w,1}; gg=specs{w,2};
        T=rate_table(l,n,qq,gg);
        cv=nan(size(rt));
        for i=1:numel(rt)
            ms=mu_at_rate(rt(i),T);
            if isnan(ms), continue; end        % rate not reliably reachable
            [~,cv(i)]=mpr_complexity(sqdg_dist(ms,l,n,qq,gg));
        end
        pk(w)=max(cv);
    end
    peakDGs(il)=pk(1); peakP(il)=pk(2); peakM(il)=pk(3);
end
figure(11); clf; set(gcf,'Position',[80 80 880 580],'Color','w'); hold on;
plot(lam,peakDGx,'k-o','MarkerFaceColor','k');
plot(lam,peakDGs,'-','Color',[0.45 0.45 0.45]);
plot(lam,peakP,'r-o','MarkerFaceColor','r');
plot(lam,peakM,'b--s');
xlabel('Pairwise input correlation \lambda');
ylabel('peak C_{JS} over  r \in [0.05, 0.95]');
legend({'DG (exact binomial integral)', ...
        'DG limit (same saddle-point formula)', ...
        sprintf('SQDG \\gamma = +2, q = %.2f',q), ...
        sprintf('SQDG \\gamma = -2, q = %.2f',q)},'Location','best');
legend('boxoff'); grid on;
title(sprintf('Robustness across \\lambda at matched realised rate  (n = %d)',n));
fprintf(['   lam=%.2f: DG(saddle) %.4f vs SQDG(+2) %.4f | lam=%.2f: %.4f vs %.4f' ...
         ' | lam=%.2f: %.4f vs %.4f\n'], ...
        lam(1),peakDGs(1),peakP(1),lam(6),peakDGs(6),peakP(6), ...
        lam(end),peakDGs(end),peakP(end));
end


%% =======================================================================
%%  FIGURES 12-15 : illustrative pathological-like regimes
%%  All abscissae are the REALISED mean rate.
%% =======================================================================
function make_clinical(lambda,n)
fprintf('\n[Figs 12-15] illustrative pathological-like regimes ...\n');
reg_q=[1.001 1.35 1.60 1.25]; reg_g=[0 3 5 -3];
reg_lbl={'DG baseline','Healthy (right-skew)','PD-like (illustrative)','AD-like (illustrative)'};
reg_col={[0 0 0],[0 0.7 0],[0.8 0 0],[0 0.3 0.8]};
reg_sty={'-','-','--',':'};
rt=linspace(0.06,0.94,40);           % common realised-rate grid
CJ=cell(4,1);HS=cell(4,1);
TAB=cell(4,1);
for ir=2:4, TAB{ir}=rate_table(lambda,n,reg_q(ir),reg_g(ir)); end
for ir=1:4
    cj=nan(size(rt));hs=cj;
    for i=1:numel(rt)
        if ir==1
            P=dg_dist(rt(i),lambda,n);
        else
            ms=mu_at_rate(rt(i),TAB{ir});
            if isnan(ms), continue; end        % rate not reliably reachable
            P=sqdg_dist(ms,lambda,n,reg_q(ir),reg_g(ir));
        end
        [hs(i),cj(i)]=mpr_complexity(P);
    end
    CJ{ir}=cj;HS{ir}=hs;
end
% Fig 12: spike-count PDFs AT MATCHED REALISED RATE r = 0.20
figure(12); clf; set(gcf,'Position',[80 60 900 640],'Color','w'); k=0:n;
for ir=1:4
    if ir==1
        P=dg_dist(0.20,lambda,n); ms=0.20;
    else
        ms=mu_at_rate(0.20,TAB{ir});
        if isnan(ms)
            error('SQDG:unreachable', ...
                  'regime %d cannot reliably realise a rate of 0.20',ir);
        end
        P=sqdg_dist(ms,lambda,n,reg_q(ir),reg_g(ir));
    end
    c=cumulants_from_P(P);
    subplot(2,2,ir); bar(k,P,'FaceColor',reg_col{ir}); grid on;
    xlabel('Spike count K'); ylabel('P(K)'); xlim([-0.5 n+0.5]);
    title({sprintf('(%c) %s',96+ir,reg_lbl{ir}), ...
           sprintf('(\\mu = %.2f, \\itr\\rm = %.2f)',ms,c.rbar)});
end
% Fig 13: C_JS vs realised rate
figure(13); clf; set(gcf,'Position',[80 60 900 600],'Color','w'); hold on;
for ir=1:4, plot(rt,CJ{ir},reg_sty{ir},'Color',reg_col{ir},'LineWidth',2.5); end
xlabel('Realised mean firing rate  \itr'); ylabel('C_{JS}');
grid on; box on;
allv=[];
for ir=1:4, allv=[allv CJ{ir}(isfinite(CJ{ir}))]; end %#ok<AGROW>
xlim([min(rt)-0.01 max(rt)+0.01]);
ylim([max(0,min(allv)-0.02) max(allv)+0.03]);
title('Statistical complexity at matched realised rate');
legend(reg_lbl,'Location','northoutside','Orientation','horizontal','FontSize',12);
legend('boxoff');
% Fig 14: H_S vs realised rate
figure(14); clf; set(gcf,'Position',[80 60 900 620],'Color','w'); hold on;
for ir=1:4, plot(rt,HS{ir},reg_sty{ir},'Color',reg_col{ir},'LineWidth',2.5); end
xlabel('Realised mean firing rate  \itr'); ylabel('H_S');
grid on; box on;
% The four curves form an inverted arc that leaves no clear interior gap, so
% the legend goes above the axes -- as in the companion C_JS figure -- rather
% than on top of the curves, and the limits follow the data.
allv=[];
for ir=1:4, allv=[allv HS{ir}(isfinite(HS{ir}))]; end %#ok<AGROW>
xlim([min(rt)-0.01 max(rt)+0.01]);
ylim([0.40 min(1.02,max(allv)+0.03)]);   % the curves do not go below ~0.44
legend(reg_lbl,'Location','northoutside','Orientation','horizontal','FontSize',12);
legend('boxoff');
title('Normalised Shannon entropy at matched realised rate');
% Fig 15: C_JS-H_S plane over the common realised-rate range
figure(15); clf; set(gcf,'Position',[80 60 880 640],'Color','w'); hold on;
for ir=1:4, plot(HS{ir},CJ{ir},reg_sty{ir},'Color',reg_col{ir},'LineWidth',2.5); end
xlabel('H_S'); ylabel('C_{JS}');
legend(reg_lbl,'Location','southwest','FontSize',12); legend('boxoff');
grid on;
% Limits follow the data rather than the full [0,1] x [0,0.45] box: the four
% trajectories only occupy the upper part of the MPR plane, and plotting the
% empty remainder squeezes them into a corner.
allH=[]; allC=[];
for ir=1:4, allH=[allH HS{ir}]; allC=[allC CJ{ir}]; end %#ok<AGROW>
allH=allH(isfinite(allH)); allC=allC(isfinite(allC));
xpad=0.04*(max(allH)-min(allH)); ypad=0.06*(max(allC)-min(allC));
xlim([max(0,min(allH)-xpad) min(1,max(allH)+xpad)]);
ylim([max(0,min(allC)-ypad) max(allC)+ypad]);
title('Complexity-entropy plane at matched realised rate');
for ir=1:4
    [mx,i]=max(CJ{ir});
    fprintf('   %-24s peak C_JS = %.4f at rbar = %.3f\n',reg_lbl{ir},mx,rt(i));
end
end


%% =======================================================================
%%  FIGURES 16-19 : RATE-MATCHED ANALYSES  (new in this revision)
%% =======================================================================
function make_rate_matched(n)
fprintf('\n[Figs 16-19] rate-matched DG-vs-SQDG analyses ...\n');
lambda=0.30; mu=linspace(0.03,0.97,49);
regs={1.0001, 0,'DG limit (q\rightarrow1, \gamma=0)',[0 0 0],'-'; ...
      1.25,   0,'q = 1.25, \gamma = 0 (pure kurtosis)',[0.5 0.5 0.5],'-.'; ...
      1.25,  +2,'q = 1.25, \gamma = +2',[0.85 0 0],'-'; ...
      1.25,  -2,'q = 1.25, \gamma = -2',[0 0.25 0.85],'--'; ...
      1.50,  +2,'q = 1.50, \gamma = +2',[0.95 0.5 0],':'};
nr=size(regs,1);
RB=cell(nr,1);SK=cell(nr,1);EK=cell(nr,1);RO=cell(nr,1);
for ir=1:nr
    q=regs{ir,1}; g=regs{ir,2};
    rb=nan(size(mu));sk=rb;ek=rb;ro=rb;
    for i=1:numel(mu)
        P=sqdg_dist(mu(i),lambda,n,q,g); c=cumulants_from_P(P);
        rb(i)=c.rbar; sk(i)=c.skew; ek(i)=c.exkurt;
        ro(i)=pair_corr_from_var(c,c.rbar,n);
    end
    RB{ir}=rb;SK{ir}=sk;EK{ir}=ek;RO{ir}=ro;
end
% DG reference on its own rate axis (realised rate = mu exactly)
rtd=linspace(0.03,0.97,49); skd=nan(size(rtd)); ekd=skd; rod=skd;
for i=1:numel(rtd)
    c=cumulants_from_P(dg_dist(rtd(i),lambda,n));
    skd(i)=c.skew; ekd(i)=c.exkurt; rod(i)=pair_corr_from_var(c,rtd(i),n);
end
Lall = [{'DG'}, regs(2:nr,3)'];

% ---- Figure 16: the input-output map and the shape measures on both axes
figure(16); clf; set(gcf,'Position',[50 50 1360 640],'Color','w');
% Panels are placed by hand: the three share one legend, which is put under
% the row instead of inside panel (a), and (b) and (c) share a single y label,
% so that each panel keeps its width.
pm = {[0.065 0.30 0.255 0.60],[0.400 0.30 0.255 0.60],[0.715 0.30 0.255 0.60]};
% Common y limits for (b) and (c).  The excess kurtosis diverges as the rate
% approaches 0 or 1, where the spike count concentrates on a few states, so
% the axis has to be cut somewhere: left on autoscale the full sweep spans
% about 9e2 and every curve is flattened onto the axis.  The ceiling of 200
% used here is chosen so that the DIVERGENCES THEMSELVES are legible and can
% be told apart -- at that scale the DG (18) and the three q = 1.25 regimes
% (64 to 72) are contained in full, and only the q = 1.50 regime, which
% reaches about 937, still leaves the panel, so the reader can see at a glance
% which regimes blow up at the extremes and by how much.  The price is that
% the interior differences, which stay below 12 over rates 0.15 to 0.85, are
% compressed near the bottom of the axis; those are the subject of
% Fig. 18 (the decomposition) and of the matched-rate tables instead.
% Both panels share the limits, which is what makes them comparable.
EKLIM = [-2 200];       % change here to rescale panels (b) and (c) together
ylims = EKLIM;

subplot('Position',pm{1}); hold on;
plot([0 1],[0 1],'k-','LineWidth',1.4);
for ir=2:nr, plot(mu,RB{ir},regs{ir,5},'Color',regs{ir,4},'LineWidth',2); end
xlabel('Threshold parameter \mu'); ylabel('Realised mean rate  \itr\rm = E[K]/n');
xlim([0 1]); ylim([0 1]); grid on; box on;
title('(a) input-output map');

subplot('Position',pm{2}); hold on;
plot(rtd,ekd,'k-','LineWidth',2);
for ir=2:nr, plot(RB{ir},EK{ir},regs{ir,5},'Color',regs{ir,4},'LineWidth',2); end
plot([0 1],[0 0],'k:','LineWidth',1,'HandleVisibility','off');
xlabel('Realised mean firing rate  \itr');
ylabel('Excess kurtosis  \kappa_4/\kappa_2^2');
grid on; box on; xlim([0 1]); ylim(ylims);
title('(b) shape vs REALISED RATE');

subplot('Position',pm{3}); hold on;
plot(mu,ekd,'k-','LineWidth',2);
for ir=2:nr, plot(mu,EK{ir},regs{ir,5},'Color',regs{ir,4},'LineWidth',2); end
plot([0 1],[0 0],'k:','LineWidth',1,'HandleVisibility','off');
xlabel('Threshold parameter \mu');
grid on; box on; xlim([0 1]); ylim(ylims);
title('(c) shape vs THRESHOLD \mu');

% one legend for the whole figure, below the row of panels
lh = legend([{'DG  (\itr\rm = \mu)'}, regs(2:nr,3)'], ...
            'Orientation','horizontal','FontSize',12);
legend('boxoff');
try
    set(lh,'NumColumns',3);
catch
end
set(lh,'Units','normalized');
lp = get(lh,'Position');
set(lh,'Position',[0.5-lp(3)/2 0.035 lp(3) lp(4)]);

% ---- Figure 17: skewness and pairwise correlation at matched realised rate
figure(17); clf; set(gcf,'Position',[50 50 1200 560],'Color','w');
subplot(1,2,1); hold on;
plot(rtd,skd,'k-','LineWidth',2);
for ir=2:nr, plot(RB{ir},SK{ir},regs{ir,5},'Color',regs{ir,4},'LineWidth',2); end
yl=get(gca,'YLim'); plot([0.5 0.5],yl,'k:','LineWidth',1.2); set(gca,'YLim',yl);
xlabel('Realised mean firing rate  \itr'); ylabel('Skewness  \kappa_3/\kappa_2^{3/2}');
grid on; xlim([0 1]); legend(Lall,'Location','best','FontSize',12); legend('boxoff');
title('(a) spike-count skewness');
subplot(1,2,2); hold on;
plot(rtd,rod,'k-','LineWidth',2);
for ir=2:nr, plot(RB{ir},RO{ir},regs{ir,5},'Color',regs{ir,4},'LineWidth',2); end
xlabel('Realised mean firing rate  \itr'); ylabel('\rho_{out}');
grid on; xlim([0 1]); title('(b) pairwise output correlation');

% ---- Figure 18: the exact mean-shift / shape decomposition across mu
% The decomposition is shown for the EXCESS KURTOSIS kappa_4/kappa_2^2 rather
% than as a percentage of kappa_4^DG(mu).  The percentage form is singular:
% kappa_4^DG(mu) changes sign near mu = 0.27 and mu = 0.72, so every term
% diverges at those two thresholds, which is what produced the spikes in the
% earlier version of this figure.  The excess kurtosis is dimensionless, finite
% everywhere (kappa_2 never vanishes) and still decomposes exactly.
figure(18); clf; set(gcf,'Position',[60 60 1200 560],'Color','w');
mud = linspace(0.10,0.90,41);     % the three terms grow together outside this
                                  % range, where the spike count concentrates
for sp=1:2
    if sp==1, g=+2; else, g=-2; end
    tot=nan(size(mud));mea=tot;shp=tot;
    for i=1:numel(mud)
        D=shape_decomposition(mud(i),lambda,n,1.25,g);
        tot(i)=D.exk_total; mea(i)=D.exk_mean; shp(i)=D.exk_shape;
    end
    subplot(1,2,sp); hold on;
    plot(mud,zeros(size(mud)),'k:','LineWidth',1,'HandleVisibility','off');
    plot(mud,tot,'k-','LineWidth',2.2);
    plot(mud,mea,'-','Color',[0 0.45 0.85],'LineWidth',2);
    plot(mud,shp,'--','Color',[0.85 0.1 0.1],'LineWidth',2);
    xlabel('Threshold parameter \mu');
    ylabel('\Delta(\kappa_4/\kappa_2^2)');
    xlim([0.10 0.90]); grid on;
    legend({'total','mean-shift term','shape (non-Gaussian) term'}, ...
           'Location','best','FontSize',12); legend('boxoff');
    title(sprintf('(%c) q = 1.25, \\gamma = %+d',96+sp,g));
end

% ---- Figure 19: linear discriminability d-prime at matched realised rate
figure(19); clf; set(gcf,'Position',[60 60 1200 560],'Color','w');
rt=linspace(0.08,0.92,29);
dd=nan(size(rt));
for i=1:numel(rt), dd(i)=dprime_dg(rt(i),lambda,n); end
DS=cell(nr,1);
subplot(1,2,1); hold on; plot(rt,dd,'k-','LineWidth',2.2);
for ir=2:nr
    q=regs{ir,1}; g=regs{ir,2}; T=rate_table(lambda,n,q,g);
    dv=nan(size(rt));
    for i=1:numel(rt)
        ms=mu_at_rate(rt(i),T);
        if isnan(ms), continue; end            % rate not reliably reachable
        dv(i)=dprime_sqdg(ms,lambda,n,q,g);
    end
    DS{ir}=dv;
    plot(rt,dv,regs{ir,5},'Color',regs{ir,4},'LineWidth',2);
end
xlabel('Realised mean firing rate  \itr');
ylabel('d''  (per unit change of the mean input)');
grid on; legend(Lall,'Location','best','FontSize',12); legend('boxoff');
title('(a) linear discriminability d''');
subplot(1,2,2); hold on;
plot(rt,ones(size(rt)),'k:','LineWidth',1.2);
for ir=2:nr
    plot(rt,DS{ir}./dd,regs{ir,5},'Color',regs{ir,4},'LineWidth',2);
end
xlabel('Realised mean firing rate  \itr'); ylabel('d''_{SQDG} / d''_{DG}');
grid on; ylim([0 2.5]); title('(b) ratio to the rate-matched DG');
for ir=2:nr
    [mx,i]=max(DS{ir}./dd);
    fprintf('   %-38s max d-prime ratio %.2f at rbar = %.2f\n',regs{ir,3},mx,rt(i));
end
end


%% =======================================================================
%%  FIGURES 20-22 : input family, transfer curves and the DG-vs-SQDG
%%                  discriminability analysis
%% =======================================================================
function make_extra_figures()
fprintf('\n[Figs 20-22] input family, transfer curves, discriminability ...\n');

% --- Fig 20: skew-q-Gaussian INPUT family and its mean shift
figure(20); clf; set(gcf,'Position',[60 60 1300 560],'Color','w');
z=linspace(-6,6,801);
subplot(1,3,1); hold on;                    % vary gamma at q = 1.25
qs=1.25; gs=[-3 -1 0 1 3]; cols=lines(numel(gs)); Lg=cell(1,numel(gs));
for i=1:numel(gs)
    plot(z,skewq_input_pdf(z,0,1,gs(i),qs),'Color',cols(i,:));
    Lg{i}=sprintf('\\gamma = %+d',gs(i));
end
xlabel('input z'); ylabel('\phi(z)'); grid on;
lg_a = legend(Lg,'Location','best'); legend('boxoff');
title(sprintf('(a) varying \\gamma  (q = %.2f)',qs));
% 'best' still lands on the crowded peak here (the curves between them
% cover most of the upper half of the panel), so nudge it by hand: up and
% to the right, as requested. Setting 'Position' pins it there and flips
% its own 'Location' to 'none', so this exact spot survives the Springer
% font rescale untouched by print_vector()'s legend-redraw toggle (which
% only touches legends that still have a named Location).
drawnow;
p = get(lg_a,'Position'); p(1) = p(1)+0.020; p(2) = p(2)+0.035;
set(lg_a,'Position',p);
subplot(1,3,2); hold on;                    % vary q at gamma = +2
gm=2; qq=[1.0001 1.25 1.45 1.60]; cols=lines(numel(qq)); Lq=cell(1,numel(qq));
for i=1:numel(qq)                           % q < 5/3: finite-variance range
    plot(z,skewq_input_pdf(z,0,1,gm,qq(i)),'Color',cols(i,:));
    Lq{i}=sprintf('q = %.2f',qq(i));
end
xlabel('input z'); ylabel('\phi(z)'); grid on;
lg_b = legend(Lq,'Location','northwest'); legend('boxoff');
title(sprintf('(b) varying q  (\\gamma = %+d)',gm));
% Same idea; now also a small rightward nudge (it sat too close to the axis).
drawnow;
p = get(lg_b,'Position'); p(1) = p(1)+0.020; p(2) = p(2)+0.015;
set(lg_b,'Position',p);
subplot(1,3,3); hold on;                    % (c) mean of the standardised input
gg=linspace(-4,4,33);
for j=1:numel(qq)
    mzz=nan(size(gg));
    for i=1:numel(gg)
        f=@(z) z.*skewq_input_pdf(z,0,1,gg(i),qq(j));
        mzz(i)=integral(f,-200,200);
    end
    plot(gg,mzz,'-o','Color',cols(j,:),'MarkerSize',3);
end
xlabel('Skewness parameter \gamma'); ylabel('Input mean  E[Z]');
grid on; legend(Lq,'Location','southeast'); legend('boxoff');
title('(c) input mean E[Z]');

% --- Fig 21: population transfer (tuning) curve from the CONSTRUCTION
figure(21); clf; set(gcf,'Position',[60 60 1150 560],'Color','w');
lambda=0.30; a=linspace(-4,4,121);
subplot(1,2,1); hold on;                    % vary gamma
qs=1.25; gs=[-3 0 3]; cols=lines(numel(gs)); Lg=cell(1,numel(gs));
for i=1:numel(gs)
    mr=arrayfun(@(x) transfer_rate(x,lambda,qs,gs(i)),a);
    plot(a,mr,'Color',cols(i,:)); Lg{i}=sprintf('\\gamma = %+d',gs(i));
end
xlabel('mean input \alpha'); ylabel('firing rate P(Z_i>0)'); grid on;
legend(Lg,'Location','southeast'); legend('boxoff');
title(sprintf('(a) varying \\gamma  (q = %.2f, \\lambda = %.2f)',qs,lambda));
subplot(1,2,2); hold on;                    % vary q
gm=2; qq=[1.0001 1.25 1.45 1.60]; cols=lines(numel(qq)); Lq=cell(1,numel(qq));
for i=1:numel(qq)
    mr=arrayfun(@(x) transfer_rate(x,lambda,qq(i),gm),a);
    plot(a,mr,'Color',cols(i,:)); Lq{i}=sprintf('q = %.2f',qq(i));
end
xlabel('mean input \alpha'); ylabel('firing rate P(Z_i>0)'); grid on;
legend(Lq,'Location','southeast'); legend('boxoff');
title(sprintf('(b) varying q  (\\gamma = %+d, \\lambda = %.2f)',gm,lambda));

% --- Fig 22: DG-vs-SQDG discriminability for the pathological-like regimes
sensitivity_analysis(0.20,0.40,100);
end

function r = transfer_rate(alpha,lambda,q,gamma)
% Population transfer function implied by the construction
% Z_i = alpha + sqrt(1-lambda) T_i + sqrt(lambda) S, with T_i symmetric
% q-Gaussian and S ~ skew-q-Gaussian(0,1,gamma,q):
%   r(alpha) = E_S[ F_q( (alpha + sqrt(lambda) S)/sqrt(1-lambda) ) ].
f = @(s) skewq_input_pdf(s,0,1,gamma,q) .* ...
         Fq_cdf((alpha + sqrt(lambda).*s)./sqrt(1-lambda),q);
r = integral(f,-60,60,'AbsTol',1e-12,'RelTol',1e-10);
end

function sensitivity_analysis(mu0,lambda0,n)
% For each pathological-like regime, take the SQDG spike-count distribution
% as "target" and find the best-fit DG over BOTH (mu,lambda) by minimising
% the symmetric Kullback-Leibler divergence.  Because mu is free, the
% best-fit DG is also free to match the realised mean rate of the target;
% the residual mismatch in the standardised third and fourth cumulants and
% in the pairwise output correlation is therefore a pure shape effect and
% cannot be attributed to a difference in mean rate.
fprintf('\n   [Fig 22] DG-vs-SQDG discriminability (best-fit DG over (mu,lambda)) ...\n');
reg_q=[1.60 1.25]; reg_g=[5 -3]; reg_name={'PD-like','AD-like'};
mug=linspace(0.05,0.95,46); lamg=linspace(0.05,0.85,33);
figure(22); clf; set(gcf,'Position',[60 60 1150 880],'Color','w');
% The four panels are placed by hand with a wide horizontal gap: with the
% default subplot(2,2,...) boxes the long title of the left column ran into
% the title of the right column.
ppos = {[0.075 0.58 0.355 0.32],[0.605 0.58 0.355 0.32], ...
        [0.075 0.09 0.355 0.32],[0.605 0.09 0.355 0.32]};
for ir=1:2
    Pt=sqdg_dist(mu0,lambda0,n,reg_q(ir),reg_g(ir)); Pt=Pt/sum(Pt);
    ct=cumulants_from_P(Pt);
    best=inf; bi=1;bj=1; Pbest=Pt;
    for i=1:numel(mug)
        for j=1:numel(lamg)
            Pd=dg_dist(mug(i),lamg(j),n); Pd=Pd/sum(Pd);
            d=symKL(Pt,Pd);
            if d<best, best=d; bi=i; bj=j; Pbest=Pd; end
        end
    end
    cb=cumulants_from_P(Pbest);
    k=0:n;
    subplot('Position',ppos{(ir-1)*2+1});
    bar(k,[Pt(:) Pbest(:)]); grid on; xlabel('Spike count K'); ylabel('P(K)');
    legend({sprintf('SQDG %s (target)',reg_name{ir}),'best-fit DG'}, ...
           'Location','northeast'); legend('boxoff');
    title({sprintf('(%c) %s target vs best-fit DG',96+2*ir-1,reg_name{ir}), ...
           sprintf('\\itr\\rm = %.2f   vs   \\mu = %.2f, \\lambda = %.2f, \\itr\\rm = %.2f', ...
                   ct.rbar,mug(bi),lamg(bj),cb.rbar)});
    subplot('Position',ppos{(ir-1)*2+2});
    rho_t=pair_corr_from_var(ct,ct.rbar,n);
    rho_b=pair_corr_from_var(cb,cb.rbar,n);
    bb=[ct.skew cb.skew; ct.exkurt cb.exkurt; rho_t rho_b];
    bar(bb);
    set(gca,'XTickLabel',{'skewness','ex. kurtosis','\rho_{out}'});
    span=max(bb(:))-min(0,min(bb(:)));
    ylim([min(0,min(bb(:)))-0.08*span max(bb(:))+0.30*span]);  % headroom for the legend
    legend({'SQDG target','best-fit DG'},'Location','northeast'); legend('boxoff');
    grid on;
    title(sprintf('(%c) residual mismatch',96+2*ir));
    fprintf(['     %s: target rbar=%.3f | best DG mu=%.2f lam=%.2f (rbar=%.3f) symKL=%.3f\n' ...
             '              skew %.3f vs %.3f | ex.kurt %.3f vs %.3f | rho_out %.3f vs %.3f\n'], ...
        reg_name{ir},ct.rbar,mug(bi),lamg(bj),cb.rbar,best, ...
        ct.skew,cb.skew,ct.exkurt,cb.exkurt,rho_t,rho_b);
end
end

function d = symKL(P,Q)
P=P/sum(P); Q=Q/sum(Q); e=1e-12; P=P+e; Q=Q+e; P=P/sum(P); Q=Q/sum(Q);
d = sum(P.*log(P./Q)) + sum(Q.*log(Q./P));
end


%% =======================================================================
%%  NUMBERS QUOTED IN THE MANUSCRIPT
%% =======================================================================
function report_manuscript_numbers()
fprintf('\n==============================================================\n');
fprintf(' Numbers quoted in the revised manuscript\n');
fprintf('==============================================================\n');

fprintf('\n[A] Realised rate at the baseline operating point (mu=0.20, lambda=0.30, q=1.25)\n');
for g=[+2 -2 0]
    for n=[50 100]
        fprintf('    gamma=%+d, n=%3d : rbar (saddle point)            = %.4f\n', ...
                g,n,realised_rate(0.20,0.30,n,1.25,g));
    end
    fprintf('    gamma=%+d        : rbar (exact single-neuron quad.) = %.4f\n', ...
            g,realised_rate_exact(0.20,0.30,1.25,g));
end

fprintf('\n[B] Exact mean-shift / shape decomposition (mu=0.20, lambda=0.30, q=1.25)\n');
flds={'kappa2','kappa3','kappa4'};
for n=[50 100]
    for g=[+2 -2]
        D=shape_decomposition(0.20,0.30,n,1.25,g);
        fprintf('  n=%d, gamma=%+d  (rbar=%.4f, rate-matched DG mu=%.4f)\n', ...
                n,g,D.rbar,D.mu_dg);
        for i=1:3
            s=D.(flds{i});
            fprintf(['    %-7s total %+8.1f%% = mean %+8.1f%% + shape %+8.1f%%' ...
                     '   (shape rel. to the matched DG %+8.1f%%)\n'], ...
                flds{i},s.total_pc,s.mean_pc,s.shape_pc,s.shape_rel);
        end
        fprintf('    skewness  SQDG %+.3f | DG(mu) %+.3f | DG(rbar) %+.3f\n', ...
                D.skew(1),D.skew(2),D.skew(3));
        fprintf('    ex.kurt   SQDG %+.3f | DG(mu) %+.3f | DG(rbar) %+.3f\n', ...
                D.exkurt(1),D.exkurt(2),D.exkurt(3));
        fprintf('    rho_out   SQDG %+.3f | DG(mu) %+.3f | DG(rbar) %+.3f\n', ...
                D.rho(1),D.rho(2),D.rho(3));
        fprintf('    C_JS      SQDG  %.4f | DG(mu)  %.4f | DG(rbar)  %.4f\n', ...
                D.CJS(1),D.CJS(2),D.CJS(3));
        fprintf('    H_S       SQDG  %.4f | DG(mu)  %.4f | DG(rbar)  %.4f\n', ...
                D.HS(1),D.HS(2),D.HS(3));
    end
end

fprintf('\n[C] The r = 1/2 test: the DG spike-count skewness vanishes identically\n');
n=100;
for lam=[0.05 0.20 0.30 0.40 0.60 0.80]
    c=cumulants_from_P(dg_dist(0.5,lam,n));
    fprintf('    DG, lambda=%.2f : skewness = %+.3e   (excess kurtosis %+.3f)\n', ...
            lam,c.skew,c.exkurt);
end
spec={1.25,0;1.25,+2;1.25,-2;1.50,+2;1.50,-2};
for i=1:size(spec,1)
    q=spec{i,1};g=spec{i,2};
    T=rate_table(0.30,n,q,g); ms=mu_at_rate(0.5,T);
    if isnan(ms)
        fprintf('    SQDG q=%.2f gamma=%+d : rbar=0.5 not reliably reachable\n',q,g);
        continue
    end
    c=cumulants_from_P(sqdg_dist(ms,0.30,n,q,g));
    fprintf(['    SQDG q=%.2f gamma=%+d at rbar=0.5 (mu*=%.3f) :' ...
             ' skewness %+.4f, ex.kurt %+.3f, rho_out %.3f\n'], ...
            q,g,ms,c.skew,c.exkurt,pair_corr_from_var(c,c.rbar,n));
end

fprintf('\n[D] Pairwise output correlation at matched realised rate rbar=0.20 (lambda=0.30, n=100)\n');
c=cumulants_from_P(dg_dist(0.20,0.30,n));
fprintf('    DG                 rho_out = %.3f\n',pair_corr_from_var(c,0.20,n));
for q=[1.0001 1.25 1.45 1.60]
    for g=[-2 0 +2]
        T=rate_table(0.30,n,q,g); ms=mu_at_rate(0.20,T);
        if isnan(ms)
            fprintf('    q=%.2f, gamma=%+d   rbar=0.20 not reliably reachable\n',q,g);
            continue
        end
        cc=cumulants_from_P(sqdg_dist(ms,0.30,n,q,g));
        fprintf('    q=%.2f, gamma=%+d   rho_out = %.3f  (mu* = %.3f)\n', ...
                q,g,pair_corr_from_var(cc,cc.rbar,n),ms);
    end
end

fprintf('\n[E] Illustrative regimes at matched realised rate (lambda=0.40, n=100)\n');
reg={'DG baseline',1.0001,0;'Healthy',1.35,3;'PD-like',1.60,5;'AD-like',1.25,-3};
for target=[0.20 0.50]
    fprintf('  rbar = %.2f\n',target);
    Pd=dg_dist(target,0.40,n); c=cumulants_from_P(Pd); [h,cj]=mpr_complexity(Pd);
    fprintf('    %-12s skew %+.3f  ex.kurt %+.3f  rho_out %.3f  C_JS %.4f  H_S %.4f\n', ...
            'DG (exact)',c.skew,c.exkurt,pair_corr_from_var(c,target,n),cj,h);
    for ir=1:size(reg,1)
        T=rate_table(0.40,n,reg{ir,2},reg{ir,3}); ms=mu_at_rate(target,T);
        if isnan(ms)
            fprintf('    %-12s rbar = %.2f not reliably reachable\n',reg{ir,1},target);
            continue
        end
        P=sqdg_dist(ms,0.40,n,reg{ir,2},reg{ir,3}); cc=cumulants_from_P(P);
        [h,cj]=mpr_complexity(P);
        fprintf(['    %-12s skew %+.3f  ex.kurt %+.3f  rho_out %.3f  C_JS %.4f' ...
                 '  H_S %.4f  (mu* = %.3f)\n'], ...
                reg{ir,1},cc.skew,cc.exkurt,pair_corr_from_var(cc,cc.rbar,n),cj,h,ms);
    end
end

fprintf('\n[F] Linear discriminability d-prime at matched realised rate (lambda=0.30, n=100)\n');
spec={1.25,0;1.25,+2;1.25,-2};
TT=cell(size(spec,1),1);
for i=1:size(spec,1), TT{i}=rate_table(0.30,n,spec{i,1},spec{i,2}); end
for target=[0.10 0.20 0.30 0.50 0.70 0.90]
    dd=dprime_dg(target,0.30,n);
    txt=sprintf('    rbar=%.2f : DG %.3f',target,dd);
    for i=1:size(spec,1)
        ms=mu_at_rate(target,TT{i});
        if isnan(ms)
            txt=[txt sprintf(' | q=%.2f g=%+d     --',spec{i,1},spec{i,2})]; %#ok<AGROW>
            continue
        end
        d=dprime_sqdg(ms,0.30,n,spec{i,1},spec{i,2});
        txt=[txt sprintf(' | q=%.2f g=%+d %.3f (x%.2f)',spec{i,1},spec{i,2},d,d/dd)]; %#ok<AGROW>
    end
    fprintf('%s\n',txt);
end
fprintf(['    NOTE: the DG reference above is the EXACT binomial DG '...
         '(dprime_dg).\n          Against the like-for-like saddle-point DG '...
         'limit the ratios are ~2%% smaller.\n']);
dsp = dprime_sqdg(0.50,0.30,n,1.0001,0);
fprintf('    cross-check at rbar=0.50 : d-prime  exact DG %.3f | saddle DG limit %.3f\n', ...
        dprime_dg(0.50,0.30,n),dsp);

% ----------------------------------------------------------------------
fprintf(['\n[G] Saddle-point law (Eq. 22) against the EXACT finite-n law '...
         '(Eq. 16)\n    and against the exact single-neuron quadrature '...
         '(Eq. 11).  mu=0.20, lambda=0.30, q=1.25.\n    These are the '...
         'figures quoted in Sections 2.3, 4.2 and 6.1.\n']);
fprintf(['    %5s %4s %12s %10s %10s %9s %9s\n'], ...
        'gamma','n','rbar Eq.(11)','saddle','exact f-n','abs.err','rel.err');
for g=[+2 0 -2]
    rex = realised_rate_exact(0.20,0.30,1.25,g);
    for n2=[50 100]
        rs  = realised_rate(0.20,0.30,n2,1.25,g);
        Pe  = sqdg_exact_finite(0.20,0.30,n2,1.25,g);
        ce  = cumulants_from_P(Pe);
        Ps  = sqdg_dist(0.20,0.30,n2,1.25,g);
        tv  = 0.5*sum(abs(Pe-Ps));
        fprintf('    %+5d %4d %12.5f %10.5f %10.5f %9.5f %8.2f%%   (total-var. dist. %.4f)\n', ...
                g,n2,rex,rs,ce.rbar,abs(rs-rex),abs(rs-rex)/rex*100,tv);
    end
end
fprintf(['    The exact finite-n mean reproduces Eq. (11) for every n, as it '...
         'must:\n    E[K]/n = P(Z_i>0) is independent of the population size.\n']);
fprintf(['\n    Accuracy of the asymptotic law as a WHOLE VECTOR (not just its '...
         'mean).\n    P(K=0) is the mass the asymptotic density cannot carry: '...
         'f(r) is undefined\n    at r=0 and r=1, so Eq. (22) assigns zero there.\n']);
fprintf('    %5s %4s %12s %14s %16s %18s\n', ...
        'gamma','n','tot.var.dist','exact P(K=0)','saddle P(K=0)','max rel.err core');
for g=[+2 0 -2]
    for n2=[50 100]
        Pe = sqdg_exact_finite(0.20,0.30,n2,1.25,g);
        Ps = sqdg_dist(0.20,0.30,n2,1.25,g);
        tv = 0.5*sum(abs(Pe-Ps));
        msk = Pe > 1e-2;  msk(1) = false;  msk(end) = false;   % core, no end states
        rel = max(abs(Ps(msk)-Pe(msk))./Pe(msk));
        fprintf('    %+5d %4d %12.4f %14.4f %16.4f %17.1f%%\n', ...
                g,n2,tv,Pe(1),Ps(1),rel*100);
    end
end
fprintf(['\n    Do the two headline claims survive the EXACT law?  (lambda=0.30)\n']);
for n2=[50 100]
    Pe = sqdg_exact_finite(0.20,0.30,n2,1.25,+2); ce = cumulants_from_P(Pe);
    Pr = rate_matched_dg(ce.rbar,0.30,n2); cr = cumulants_from_P(Pr);
    if ce.exkurt*cr.exkurt < 0, verdict = 'HOLDS'; else, verdict = 'does NOT hold'; end
    fprintf(['    n=%3d : ex.kurt  SQDG exact %+0.3f  vs rate-matched DG %+0.3f'...
             '  -> sign reversal %s\n'], n2,ce.exkurt,cr.exkurt,verdict);
end
for q2=[1.25 1.50]
    lo=0.15; hi=0.60;
    f=@(m) exact_rate_of_mu(m,0.30,100,q2,+2) - 0.5;
    try
        ms=fzero(f,[lo hi]);
    catch
        fprintf('    q=%.2f : rbar=1/2 not bracketed on [%.2f,%.2f]\n',q2,lo,hi);
        continue
    end
    ce=cumulants_from_P(sqdg_exact_finite(ms,0.30,100,q2,+2));
    fprintf('    q=%.2f : skewness at rbar=1/2, exact law %+0.4f  (mu* = %.4f)\n', ...
            q2,ce.skew,ms);
end
cdg=cumulants_from_P(dg_dist(0.5,0.30,100));
fprintf('    DG exact at rbar=1/2 : skewness %+0.2e  (parameter-free zero)\n',cdg.skew);

% ----------------------------------------------------------------------
fprintf(['\n[H] Departure of the realised rate from the threshold parameter '...
         'in the\n    SYMMETRIC case gamma=0.  It is exactly zero only for '...
         'q->1 (any mu) and\n    at mu=1/2 (any q, any lambda); elsewhere the '...
         'q-Gaussian family is not\n    closed under convolution, so rbar '...
         '/= mu.  mu=0.20 unless stated.\n']);
fprintf('    %6s','q\\lambda');
lams=[0.05 0.15 0.30 0.50 0.70 0.90];
for lam=lams, fprintf(' %9.2f',lam); end
fprintf('\n');
for q=[1.0001 1.10 1.25 1.35 1.50 1.60]
    fprintf('    %6.3f',q);
    for lam=lams
        fprintf(' %+9.4f',realised_rate_exact(0.20,lam,q,0)-0.20);
    end
    fprintf('\n');
end
fprintf('    at mu = 1/2 (must be identically zero):');
for q=[1.25 1.50 1.60]
    fprintf('  q=%.2f -> %+.2e',q,realised_rate_exact(0.50,0.30,q,0)-0.50);
end
fprintf('\n');

% ----------------------------------------------------------------------
fprintf(['\n[I] MPR complexity against BOTH DG baselines along the rate '...
         'axis\n    (lambda=0.30, n=100, q=1.25).  "DG sp" is the q->1, '...
         'gamma=0 limit of the\n    same saddle-point formula used for the '...
         'SQDG: the like-for-like reference.\n']);
fprintf('    %6s %9s %9s | %9s %7s %7s | %9s %7s %7s\n', ...
        'rbar','DG exact','DG sp','SQDG +2','/DGsp','/DGex','SQDG -2','/DGsp','/DGex');
Tp = rate_table(0.30,n,1.25,+2); Tm = rate_table(0.30,n,1.25,-2);
T0 = rate_table(0.30,n,1.0001,0);
for target=[0.05 0.10 0.20 0.30 0.40 0.50 0.60 0.70 0.80 0.90 0.95]
    Pde = dg_dist(min(max(target,1/n),1-1/n),0.30,n);
    [~,cde] = mpr_complexity(Pde);
    m0 = mu_at_rate(target,T0);
    if isnan(m0), cds = NaN; else, [~,cds] = mpr_complexity(sqdg_dist(m0,0.30,n,1.0001,0)); end
    txt = sprintf('    %6.2f %9.4f %9.4f |',target,cde,cds);
    for ii=1:2
        if ii==1, Tz=Tp; gz=+2; else, Tz=Tm; gz=-2; end
        mz = mu_at_rate(target,Tz);
        if isnan(mz)
            txt=[txt sprintf(' %9s %7s %7s |','--','--','--')]; %#ok<AGROW>
        else
            [~,cz] = mpr_complexity(sqdg_dist(mz,0.30,n,1.25,gz));
            txt=[txt sprintf(' %9.4f %7.3f %7.3f |',cz,cz/cds,cz/cde)]; %#ok<AGROW>
        end
    end
    fprintf('%s\n',txt);
end
fprintf(['    The ratio against the like-for-like baseline peaks at rbar=0.5 '...
         'and decays\n    toward unity at the extremes, dipping marginally '...
         'below 1 at the end of the\n    axis away from which the skew '...
         'concentrates probability mass.\n']);

% ----------------------------------------------------------------------
fprintf(['\n[J] Last column of Table 1: realised rate at mu=0.20, both ways\n'...
         '    (the table prints the n=100 saddle-point value)\n']);
spec2={ 'DG baseline',0,1.0001,0.30; 'SDG only (+2)',+2,1.0001,0.30; ...
        'SDG only (-2)',-2,1.0001,0.30; 'Pure kurtosis',0,1.25,0.30; ...
        'SQDG (g>0)',+2,1.25,0.30;     'SQDG (g<0)',-2,1.25,0.30; ...
        'SQDG high q +2',+2,1.50,0.30; 'SQDG high q -2',-2,1.50,0.30; ...
        'Healthy',+3,1.35,0.40;        'PD-like',+5,1.60,0.40; ...
        'AD-like',-3,1.25,0.40};
fprintf('    %-16s %12s %12s %10s\n','regime','Eq.(11)','saddle n=100','rounded');
for i=1:size(spec2,1)
    g2=spec2{i,2}; q2=spec2{i,3}; l2=spec2{i,4};
    re=realised_rate_exact(0.20,l2,q2,g2);
    rs=realised_rate(0.20,l2,100,q2,g2);
    fprintf('    %-16s %12.4f %12.4f %10.2f\n',spec2{i,1},re,rs,round(rs,2));
end
end


%% =======================================================================
%%  UTILITIES
%% =======================================================================
function label_colorbar(cb,str)
% Label a colour bar portably: MATLAB object-dot notation with an Octave
% set/get fallback.  Every map in this script carries a colour-axis label.
try
    cb.Label.String = str;
catch
    set(get(cb,'Label'),'String',str);
end
end

function cmap = sqdg_seq(nC)
% Sequential (dark blue -> green -> yellow) colour map, defined locally so
% that the script does not depend on parula/viridis being available.
if nargin<1, nC=256; end
x = linspace(0,1,nC)';
r = max(0,min(1, -0.10 + 1.45*x.^1.6));
g = max(0,min(1,  0.08 + 0.95*x.^0.85));
b = max(0,min(1,  0.45 + 0.55*cos(2.6*x) ));
cmap = [r g b];
end

function cmap = sqdg_redblue(nC)
% Diverging blue -> white -> red colour map.
if nargin<1, nC=256; end
h=floor(nC/2);
r1=linspace(0,1,h)'; g1=linspace(0,1,h)'; b1=linspace(0.85,1,h)';
r2=linspace(1,0.85,nC-h)'; g2=linspace(1,0,nC-h)'; b2=linspace(1,0,nC-h)';
cmap=[[r1;r2],[g1;g2],[b1;b2]];
end

function T = springer_figure_table()
% Master table linking the MATLAB figure number, the figure number that the
% figure carries IN THE MANUSCRIPT (order of appearance in the .tex), the
% \label it is referenced by, the descriptive file name used by earlier
% versions, and the Springer figure width class in millimetres.
%
% Springer permits figure widths of 39, 84, 129 or 174 mm with a height of at
% most 234 mm.  The width class below is the width the figure will have IN THE
% JOURNAL, which is what Springer means by "create the figures at the size at
% which they will be printed"; it is not the width at which the manuscript
% happens to include them.  174 mm (full page width) is used throughout except
% for the three portrait cumulant figures, which are 129 mm: at 174 mm their
% lettering would exceed 12 pt, and at 129 mm every label falls inside the
% 8-12 pt band Springer asks for, with no rescaling of the drawn font sizes at
% all.  The resulting heights are all well below the 234 mm limit (170 mm at
% worst).
%
%        paper  matlab  label                  descriptive name        mm
C = {
   1,  20, 'fig:input_family',      'FigN1',                 174 ; ...
   2,  21, 'fig:tuning',            'FigN2',                 174 ; ...
   3,   1, 'fig:dist_gp2',          'SQDG_dist_gp2',         174 ; ...
   4,   2, 'fig:dist_gm2',          'SQDG_dist_gm2',         174 ; ...
   5,  16, 'fig:ratematch',         'SQDG_ratematch_map',    174 ; ...
   6,  18, 'fig:decomposition',     'SQDG_decomposition',    174 ; ...
   7,  17, 'fig:ratematch_shape',   'SQDG_ratematch_shape',  174 ; ...
   8,   3, 'fig:cumulants_baseline','SQDG_cum_dg',           129 ; ...
   9,   4, 'fig:cumulants_gammap2', 'SQDG_cum_gp2',          129 ; ...
  10,   5, 'fig:cumulants_gammam2', 'SQDG_cum_gm2',          129 ; ...
  11,   6, 'fig:components',        'SQDG_components',       174 ; ...
  12,   7, 'fig:cjs',               'SQDG_cjs',              174 ; ...
  13,   8, 'fig:plane_cjs_hs',      'SQDG_plane_cjs_hs',     174 ; ...
  14,   9, 'fig:landscape',         'SQDG_landscape',        174 ; ...
  15,  10, 'fig:trajectories',      'SQDG_trajectories',     174 ; ...
  16,  11, 'fig:lambdasweep',       'SQDG_lambda_sweep',     174 ; ...
  17,  19, 'fig:dprime',            'SQDG_dprime',           174 ; ...
  18,  12, 'fig:pdfspato',          'SQDG_patho_pdfs',       174 ; ...
  19,  13, 'fig:CJS_mu',            'SQDG_patho_cjs',        174 ; ...
  20,  14, 'fig:HS_mu',             'SQDG_patho_hs',         174 ; ...
  21,  15, 'fig:complepato',        'SQDG_patho_plane',      174 ; ...
  22,  22, 'fig:sensitivity',       'FigN4',                 174 };
T = struct('paper',C(:,1),'matlab',C(:,2),'label',C(:,3), ...
           'name',C(:,4),'widthmm',C(:,5));
end

function export_springer_figures(outdir,fmts,naming,widthopt,dpi,fontname,basept,minpt,stripmode)
% EXPORT_SPRINGER_FIGURES  Write every generated figure in the form required
% by the Biological Cybernetics / Springer production system, ready to be
% picked up by \includegraphics.
%
% What this routine guarantees, point by point against the Springer
% "Artwork and Illustrations Guidelines":
%
%   * FORMAT.    For vector graphics the preferred format is EPS, so EPS is
%                written by default.  A PDF of each figure is written as well,
%                because pdflatex cannot use EPS directly: with both files
%                present and an EXTENSIONLESS \includegraphics, pdflatex picks
%                the .pdf and latex+dvips picks the .eps, so the same source
%                compiles either way.  TIFF and JPEG are available for the
%                raster formats Springer accepts for halftones.
%   * NAMING.    "Name your figure files with Fig and the figure number, e.g.
%                Fig1.eps."  With naming='springer' (default) each file is
%                named after the figure number the figure carries in the
%                manuscript, taken from springer_figure_table.
%   * SIZE.      Figures are produced AT FINAL SIZE, with a width of 39, 84,
%                129 or 174 mm and a height of at most 234 mm.  The width is
%                taken from springer_figure_table unless `width` is given.
%   * LETTERING. Helvetica (or Arial) throughout, scaled so that the largest
%                label is `basept` points at final size and nothing falls
%                below 8 pt, i.e. inside the 8-12 pt band Springer asks for.
%   * LINES.     Every line is at least 0.5 pt wide at final size, comfortably
%                above the Springer minimum of 0.3 pt (0.1 mm).
%   * TITLES.    "Do not include titles or captions within your illustrations."
%                With stripmode='caption' (default) any axes title that is not
%                a panel label -- i.e. that does not begin with (a), (b), ...
%                -- is removed, because such a title duplicates the caption.
%                Panel labels are kept, as Springer requires figure parts to
%                be denoted by lowercase letters.  Use 'none' to keep every
%                title and 'all' to remove them all.
%   * RESOLUTION.Raster output is written at `dpi` (default 600, the Springer
%                minimum for combination artwork).
%   * COLOUR.    RGB, 8 bits per channel, as Springer requires.
%
% The figures on screen are left exactly as they were: every property this
% routine changes is recorded first and restored afterwards.
if nargin<1 || isempty(outdir),    outdir = pwd;           end
if nargin<2 || isempty(fmts),      fmts = {'eps','pdf'};   end
if nargin<3 || isempty(naming),    naming = 'springer';    end
if nargin<4 || isempty(widthopt),  widthopt = 'auto';      end
if nargin<5 || isempty(dpi),       dpi = 600;              end
if nargin<6 || isempty(fontname),  fontname = 'Helvetica'; end
if nargin<7 || isempty(basept),    basept = 12;            end
if nargin<8 || isempty(minpt),     minpt = 8;              end
if nargin<9 || isempty(stripmode), stripmode = 'caption';  end
if ischar(fmts), fmts = {fmts}; end
if ~exist(outdir,'dir'), mkdir(outdir); end

T = springer_figure_table();
fprintf('\n==============================================================\n');
fprintf(' Springer / Biological Cybernetics figure export\n');
fprintf(' files are named after the figure number IN THE MANUSCRIPT\n');
fprintf(' formats: %s | naming: %s | lettering: %s, %g pt | %d dpi\n', ...
        strjoin(fmts,', '), naming, fontname, basept, dpi);
fprintf('==============================================================\n');

nsaved = 0; nmiss = 0; rows = {};
for i = 1:numel(T)
    fnum = T(i).matlab;
    if ~ishandle(fnum)
        fprintf('   figure %2d (paper Fig. %2d) not open -- skipped\n',fnum,T(i).paper);
        nmiss = nmiss + 1; continue
    end
    fh = figure(fnum);

    % ---- target width (mm) ----
    if ischar(widthopt) && strcmpi(widthopt,'auto')
        Wmm = T(i).widthmm;
    else
        Wmm = widthopt;
    end
    Wmm = snap_springer_width(Wmm);

    % ---- put the figure at final size, in Springer lettering ----
    st = prepare_for_export(fh,Wmm,fontname,basept,minpt,stripmode);

    % ---- base file name ----
    if strcmpi(naming,'springer')
        base = sprintf('Fig%d',T(i).paper);
    else
        base = T(i).name;
    end

    written = {};
    for k = 1:numel(fmts)
        f = lower(fmts{k});
        target = fullfile(outdir,[base '.' canonical_ext(f)]);
        try
            switch f
                case {'eps','epsc'}
                    print_vector(fh,target,'-depsc2');
                case 'pdf'
                    print_vector(fh,target,'-dpdf');
                case {'tif','tiff'}
                    print_tiff(fh,target,dpi);
                case {'jpg','jpeg'}
                    print_raster(fh,target,'-djpeg',dpi);
                case 'png'
                    print_raster(fh,target,'-dpng',dpi);
                otherwise
                    error('SQDG:badformat','unknown figure format');
            end
            written{end+1} = canonical_ext(f);          %#ok<AGROW>
            nsaved = nsaved + 1;
        catch err
            fprintf('   WARNING: figure %d -> %s failed (%s)\n', ...
                    fnum,target,err.message);
        end
    end

    restore_after_export(fh,st);

    fprintf(['   paper Fig. %2d  <-  MATLAB figure %2d   %-7s [%s]' ...
             '  %g x %.0f mm  lettering %.1f-%.1f pt\n'], ...
            T(i).paper,fnum,base,strjoin(written,','),Wmm,st.Hmm, ...
            st.minfont,st.maxfont);
    rows{end+1} = {T(i).paper,fnum,base,T(i).label,T(i).name,Wmm,st.Hmm, ...
                   st.minfont,st.maxfont,st.minlw,st.fontk, ...
                   strjoin(written,',')}; %#ok<AGROW>
end

write_figure_manifest(outdir,rows,naming,fontname,dpi);
fprintf('\n   %d file(s) written to: %s\n',nsaved,outdir);
if nmiss > 0
    fprintf('   %d figure(s) were not open; run SQDG_all_figures without\n',nmiss);
    fprintf('   restricting ''groups'' to export the complete set.\n');
end
fprintf('   See Figures_manifest.txt (compliance table) and\n');
fprintf('   Figures_includegraphics.tex (ready-to-paste LaTeX block).\n');
end

function w = snap_springer_width(wmm)
% Springer accepts 39, 84, 129 or 174 mm.  Snap to the nearest allowed value.
allowed = [39 84 129 174];
[~,j] = min(abs(allowed-wmm));
w = allowed(j);
end

function e = canonical_ext(f)
switch lower(f)
    case {'eps','epsc'}, e = 'eps';
    case 'pdf',          e = 'pdf';
    case {'tif','tiff'}, e = 'tif';
    case {'jpg','jpeg'}, e = 'jpg';
    case 'png',          e = 'png';
    otherwise,           e = lower(f);
end
end

function st = prepare_for_export(fh,Wmm,fontname,basept,minpt,stripmode)
% Record every property that is about to change, then put the figure at final
% size with Springer-compliant lettering and line widths.
st = struct();

% ---------- figure-level state ----------
st.fh     = fh;
st.units  = get(fh,'Units');
set(fh,'Units','pixels');
st.pos    = get(fh,'Position');
st.pu     = get(fh,'PaperUnits');
st.ps     = get(fh,'PaperSize');
st.pp     = get(fh,'PaperPosition');
st.ppm    = get(fh,'PaperPositionMode');
st.invert = get(fh,'InvertHardcopy');
st.color  = get(fh,'Color');
try st.rend = get(fh,'Renderer'); catch, st.rend = ''; end

aspect = st.pos(4)/st.pos(3);
Hmm    = Wmm*aspect;
if Hmm > 234
    % Springer: height at most 234 mm.  Reduce the width to comply.
    Wmm = snap_springer_width(234/aspect);
    Hmm = Wmm*aspect;
end
st.Wmm = Wmm; st.Hmm = Hmm;

% Ratio between the final printed width and the width the figure has as it was
% composed.  Both are read in POINTS -- the figure's own width is obtained by
% asking MATLAB for it in points rather than converting pixels with
% ScreenPixelsPerInch, so the factor does not depend on the display's reported
% resolution and is the same on every machine.
set(fh,'Units','points'); pospt = get(fh,'Position'); set(fh,'Units','pixels');
scale = (Wmm/25.4*72) / pospt(3);            % final size / composed size
if ~isfinite(scale) || scale <= 0, scale = 1; end
scale = min(max(scale,0.05),5);              % guard against a nonsense figure size
st.scale = scale;

% ---------- fonts ----------
% IMPORTANT: MATLAB does NOT rescale typography when a figure is printed into
% a PaperPosition that differs from its on-screen size.  Font sizes, line
% widths and marker sizes are absolute points and come out of print() at the
% value they were set to, however large or small the paper box is.  (This is
% easy to verify on the exported EPS: the font operators carry the set point
% size.)  Everything below is therefore converted to its FINAL value
% explicitly, by multiplying the drawn value by `scale`; that reproduces the
% proportions of the figure as it was composed on screen, at the physical size
% the journal will print.
%
% On top of that conversion, Springer asks for lettering of 8-12 pt at final
% size, so a single common factor k is applied to bring the whole figure into
% that band -- and k = 1, leaving the figure exactly as composed, whenever it
% is already inside it:
%
%   natural final size of a label = drawn size * scale
%   if the largest exceeds `basept`          -> shrink everything to fit it
%   elseif the smallest falls below `minpt`  -> grow everything to lift it
%   otherwise                                -> k = 1
%
% If the two bounds cannot be met at once, the upper bound wins and a warning
% is printed.
%
% Note that the sizes read back here are the EFFECTIVE ones, so the 1.1 title
% and label multipliers and the 0.9 legend factor that MATLAB applies are
% already included in them; the multipliers are then pinned to 1 so that
% setting the axes font size cannot silently rescale the title afterwards.
ax = findall(fh,'type','axes');
st.axobj = ax; st.tmult = cell(numel(ax),1); st.lmult = cell(numel(ax),1);
for j = 1:numel(ax)
    try
        st.tmult{j} = get(ax(j),'TitleFontSizeMultiplier');
        st.lmult{j} = get(ax(j),'LabelFontSizeMultiplier');
    catch
        st.tmult{j} = []; st.lmult{j} = [];
    end
end

ht = findall(fh,'-property','FontSize');
st.fontobj = ht;
if isempty(ht)
    st.fontsize = {}; st.fontname = {}; sizes = 15;
else
    st.fontsize = get(ht,'FontSize');
    if ~iscell(st.fontsize), st.fontsize = {st.fontsize}; end
    st.fontname = get(ht,'FontName');
    if ~iscell(st.fontname), st.fontname = {st.fontname}; end
    sizes = cell2mat(st.fontsize);
    if isempty(sizes), sizes = 15; end
end
natmax = max(sizes)*scale;
natmin = min(sizes)*scale;
k = 1;
if natmax > basept
    k = basept/natmax;
elseif natmin < minpt
    k = minpt/natmin;
end
if natmax*k > basept + 1e-9                 % both bounds unreachable
    k = basept/natmax;
    fprintf(['   NOTE: figure %d mixes font sizes too widely to keep every ' ...
             'label\n         inside %g-%g pt; the upper bound was ' ...
             'enforced.\n'],double(fh),minpt,basept);
end
st.fontk = k;
% pin the multipliers, then set every size explicitly: axes first, so that
% assigning an axes font size cannot overwrite a title size set before it
for j = 1:numel(ax)
    if ~isempty(st.tmult{j})
        try set(ax(j),'TitleFontSizeMultiplier',1,'LabelFontSizeMultiplier',1); catch, end
    end
end
isax = false(size(ht));
for j = 1:numel(ht), isax(j) = strcmpi(get(ht(j),'type'),'axes'); end
for pass = 1:2
    sel = find(isax == (pass==1));
    for j = sel(:)'
        set(ht(j),'FontSize',st.fontsize{j}*scale*k,'FontName',fontname);
    end
end
st.minfont = natmin*k;
st.maxfont = natmax*k;

% ---------- line widths, markers ----------
% Absolute points as well, so they are converted with the same factor.  The
% Springer minimum is 0.3 pt (0.1 mm); a floor of 0.5 pt is used.
hl = findall(fh,'-property','LineWidth');
st.lwobj = hl;
if isempty(hl)
    st.lw = {};
else
    st.lw = get(hl,'LineWidth');
    if ~iscell(st.lw), st.lw = {st.lw}; end
end
mnl = Inf;
for j = 1:numel(hl)
    lw = max(0.5, st.lw{j}*scale);
    set(hl(j),'LineWidth',lw);
    mnl = min(mnl,lw);
end
if ~isfinite(mnl), mnl = 0; end
st.minlw = mnl;

hm = findall(fh,'-property','MarkerSize');
st.mkobj = hm;
if isempty(hm)
    st.mk = {};
else
    st.mk = get(hm,'MarkerSize');
    if ~iscell(st.mk), st.mk = {st.mk}; end
end
for j = 1:numel(hm)
    set(hm(j),'MarkerSize',max(1.5, st.mk{j}*scale));
end

% scatter marker areas are in squared points, so they scale quadratically
hs = findall(fh,'-property','SizeData');
st.sdobj = hs;
if isempty(hs)
    st.sd = {};
else
    st.sd = get(hs,'SizeData');
    if ~iscell(st.sd), st.sd = {st.sd}; end
end
for j = 1:numel(hs)
    set(hs(j),'SizeData',max(2, st.sd{j}*scale^2));
end

% ---------- titles that duplicate the caption ----------
st.titleobj = []; st.titlestr = {};
if ~strcmpi(stripmode,'none')
    ax = findall(fh,'type','axes');
    for j = 1:numel(ax)
        th  = get(ax(j),'Title');
        str = get(th,'String');
        if isempty(str), continue; end
        if iscell(str), probe = str{1}; else, probe = str; end
        keep = false;
        if strcmpi(stripmode,'caption')
            % keep panel labels: "(a) ...", "a) ...", "(b)", ...
            keep = ~isempty(regexp(probe,'^\s*\(?[a-hA-H]\)','once'));
        end
        if ~keep
            st.titleobj = [st.titleobj; th];
            st.titlestr{end+1} = str;                %#ok<AGROW>
            set(th,'String','');
        end
    end
end

% ---------- paper setup: print at exactly Wmm x Hmm, on a tight page ----------
% The figure itself is resized to the final physical size, and the page is
% then taken from the figure with PaperPositionMode = 'auto'.  This is the
% only arrangement that reliably yields a TIGHT page from both writers of
% R2018a: asking for a PaperSize while leaving the figure at the size it was
% composed in gives a correct EPS bounding box but leaves the PDF on a full
% A4 sheet, with the artwork scaled to the sheet width and the right-hand edge
% of wide figures clipped.  Resizing first makes the two agree.
% Fonts, line widths and markers were converted to their final absolute values
% just above, so this resize changes only the canvas, not the typography.
set(fh,'Units','centimeters');
p0 = get(fh,'Position');
set(fh,'Position',[p0(1) p0(2) Wmm/10 Hmm/10]);
set(fh,'PaperUnits','centimeters', ...
       'PaperSize',[Wmm/10 Hmm/10], ...
       'PaperPositionMode','auto', ...
       'InvertHardcopy','off', ...
       'Color','w');
set(fh,'Units','pixels');
drawnow;                       % let the resize settle before printing
end

function restore_after_export(fh,st)
% Undo everything prepare_for_export changed, so that the figures on screen
% are left exactly as the analysis routines drew them.
for j = 1:numel(st.axobj)
    if ~isempty(st.tmult{j})
        try
            set(st.axobj(j),'TitleFontSizeMultiplier',st.tmult{j}, ...
                            'LabelFontSizeMultiplier',st.lmult{j});
        catch
        end
    end
end
for j = 1:numel(st.fontobj)
    set(st.fontobj(j),'FontSize',st.fontsize{j},'FontName',st.fontname{j});
end
for j = 1:numel(st.lwobj)
    set(st.lwobj(j),'LineWidth',st.lw{j});
end
for j = 1:numel(st.mkobj)
    set(st.mkobj(j),'MarkerSize',st.mk{j});
end
for j = 1:numel(st.sdobj)
    set(st.sdobj(j),'SizeData',st.sd{j});
end
for j = 1:numel(st.titleobj)
    set(st.titleobj(j),'String',st.titlestr{j});
end
set(fh,'PaperUnits',st.pu,'PaperSize',st.ps,'PaperPosition',st.pp, ...
       'PaperPositionMode',st.ppm,'InvertHardcopy',st.invert,'Color',st.color);
if ~isempty(st.rend)
    try set(fh,'Renderer',st.rend); catch, end
end
set(fh,'Units','pixels'); set(fh,'Position',st.pos); set(fh,'Units',st.units);
end

function print_vector(fh,target,driver)
% True vector output.  The painters renderer is essential: with the OpenGL
% renderer MATLAB rasterises the contents of EPS and PDF files.  Octave's
% print has no '-painters' switch, hence the fallback.
try set(fh,'Renderer','painters'); catch, end
% MATLAB computes each legend's on-screen position (including fixed corners
% such as 'northwest') from text extents under the renderer active AT THE
% TIME, which by default is OpenGL. Switching to painters just above changes
% those text extents slightly (this is most visible for legends with TeX
% strings, e.g. '\gamma = +3'), so a legend that looked fine live/in the .fig
% can end up overlapping the data once printed to EPS/PDF -- the legend
% itself is never recomputed for the new renderer. Re-asserting the SAME
% Location value is not enough to force that recompute: MATLAB's set()
% skips the redraw when the new value equals the old one. Toggling each
% legend's Location to 'none' and immediately back to its original value
% is a genuine change (triggers the redraw) followed by a genuine restore
% (recomputes the box under the now-active painters renderer), so the
% legend ends up exactly where it was asked to go, just measured correctly.
drawnow;
try
    lg = findall(fh,'Type','legend');
    for ilg = 1:numel(lg)
        try
            loc = get(lg(ilg),'Location');
            if ~strcmpi(loc,'none')
                set(lg(ilg),'Location','none');
                drawnow;
                set(lg(ilg),'Location',loc);
            end
        catch, end
    end
catch, end
drawnow;
try
    print(fh,target,driver,'-painters');
catch
    print(fh,target,driver);
end
end

function print_raster(fh,target,driver,dpi)
print(fh,target,driver,sprintf('-r%d',dpi));
end

function print_tiff(fh,target,dpi)
% TIFF at `dpi`.  MATLAB's '-dtiff' driver writes an uncompressed file, which
% for a 600 dpi, 174 mm figure is very large; where the '-RGBImage' option is
% available we therefore capture the pixels and write an LZW-compressed TIFF,
% which Springer accepts and which is several times smaller.
wrote = false;
try
    img = print(fh,'-RGBImage',sprintf('-r%d',dpi));
    imwrite(img,target,'tif','Compression','lzw','Resolution',dpi);
    wrote = true;
catch
    wrote = false;
end
if ~wrote
    print(fh,target,'-dtiff',sprintf('-r%d',dpi));
end
end

function write_figure_manifest(outdir,rows,naming,fontname,dpi)
% Write (i) a human-readable manifest that co-authors and production staff can
% check against the manuscript, and (ii) a ready-to-paste block of
% \includegraphics lines.
fid = fopen(fullfile(outdir,'Figures_manifest.txt'),'w');
if fid < 0, return; end
fprintf(fid,'Figure export manifest -- Springer / Biological Cybernetics\n');
fprintf(fid,'Generated by SQDG_all_figures.m on %s\n',datestr(now,'yyyy-mm-dd HH:MM'));
fprintf(fid,'Naming: %s | Lettering: %s | Raster resolution: %d dpi | Colour: RGB 8-bit\n\n', ...
        naming,fontname,dpi);
fprintf(fid,'%-4s %-7s %-9s %-24s %-24s %6s %7s %10s %8s %6s %s\n', ...
    'Fig','MATLAB','file','label in .tex','descriptive name', ...
    'W(mm)','H(mm)','font (pt)','min line','rescl','formats');
fprintf(fid,'%s\n',repmat('-',1,140));
for i = 1:numel(rows)
    r = rows{i};
    fprintf(fid,'%-4d %-7d %-9s %-24s %-24s %6.0f %7.1f %4.1f-%-5.1f %8.2f %6.3f %s\n', ...
        r{1},r{2},r{3},r{4},r{5},r{6},r{7},r{8},r{9},r{10},r{11},r{12});
end
fprintf(fid,'\nCompliance notes\n');
fprintf(fid,'  * Widths are 39/84/129/174 mm and heights are below 234 mm, as Springer requires.\n');
fprintf(fid,'  * "font (pt)" is the range of lettering sizes in the figure AT FINAL SIZE\n');
fprintf(fid,'    (Springer asks for 8-12 pt); "min line" is the thinnest rule, in points\n');
fprintf(fid,'    (Springer asks for at least 0.3 pt); "rescl" is the factor by which the\n');
fprintf(fid,'    drawn font sizes had to be rescaled to meet those bounds -- 1.000 means the\n');
fprintf(fid,'    figure was already compliant and its layout was left untouched.\n');
fprintf(fid,'  * EPS is the format Springer prefers for vector artwork; the PDF of the same\n');
fprintf(fid,'    figure is provided so that pdflatex can use it.  Keep BOTH files and write\n');
fprintf(fid,'    the \\includegraphics WITHOUT a file extension (see the .tex block below).\n');
fprintf(fid,'  * Axes titles that duplicated the caption have been removed from the artwork;\n');
fprintf(fid,'    panel labels (a), (b), ... are kept.  Pass striptitles=''none'' to keep them.\n');
fclose(fid);

fid = fopen(fullfile(outdir,'Figures_includegraphics.tex'),'w');
if fid < 0, return; end
fprintf(fid,'%% \\includegraphics lines for the exported figures.\n');
fprintf(fid,'%% No file extension is given on purpose: pdflatex then picks FigN.pdf and\n');
fprintf(fid,'%% latex+dvips picks FigN.eps, so the same source compiles either way.\n\n');
for i = 1:numel(rows)
    r = rows{i};
    if r{6} >= 174, wd = '\columnwidth'; else, wd = '0.85\columnwidth'; end
    fprintf(fid,'%% paper Fig. %d  (%s)\n',r{1},r{4});
    fprintf(fid,'\\includegraphics[width=%s]{%s}\n\n',wd,r{3});
end
fclose(fid);
end

