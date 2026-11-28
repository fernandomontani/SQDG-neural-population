function out = report_manuscript_numbers(varargin)
%REPORT_MANUSCRIPT_NUMBERS  Print (and save) every number quoted in the paper.
%
%   "The Skew-q-Dichotomized Gaussian model: input skewness and kurtosis
%    reshape neural population coding beyond mean-rate effects"
%    F. Miceli & F. Montani, Biological Cybernetics (second revision).
%
%   This is the entry point referred to in the Data/Code Availability
%   statement.  It recomputes, from scratch, every numerical value quoted
%   in the manuscript and in the Supplementary Material, prints them to the
%   command window in ten labelled blocks [A]-[J], and writes the same text
%   to a file so that it can be checked against the paper.
%
%   It generates NO figures: use SQDG_all_figures for those.
%
% USAGE
%   report_manuscript_numbers
%       Print the report and write it to report_manuscript_numbers.txt in
%       the current folder.
%
%   report_manuscript_numbers('outfile','numbers.txt')
%       Write to a different file.  Pass '' to write no file at all.
%
%   report_manuscript_numbers('echo',false)
%       Write the file quietly, without printing to the command window.
%
%   txt = report_manuscript_numbers(...)
%       Also return the whole report as a char array.
%
% WHAT IT REPORTS
%   [A] Realised rate at the baseline operating point, saddle point vs the
%       exact single-neuron quadrature
%   [B] The exact mean-shift / shape decomposition
%   [C] The parameter-free r = 1/2 test
%   [D] Pairwise output correlation at matched realised rate
%   [E] The four illustrative regimes at matched realised rate
%   [F] Linear discriminability d'
%   [G] Saddle-point law (Eq. 22) against the exact finite-n law (Eq. 16)
%   [H] Departure of the realised rate from the threshold parameter
%   [I] MPR complexity against BOTH DG baselines
%   [J] Last column of Table 1, computed both ways
%
% REQUIREMENTS
%   SQDG_all_figures.m must be on the MATLAB path (same folder is enough).
%   All of the numerics live in that file and are NOT duplicated here, so
%   the report can never drift from the code that makes the figures.
%   MATLAB R2018a with the Statistics and Machine Learning Toolbox, or GNU
%   Octave with the 'statistics' package.
%
%   Note on naming: SQDG_all_figures.m contains a subfunction of this same
%   name.  That is deliberate and harmless -- MATLAB resolves a subfunction
%   before a file of the same name, so inside SQDG_all_figures the
%   subfunction is used, and from the command line this file is used.  This
%   file only calls the other one; it computes nothing itself.

% ---------- options (parsed by hand, so it behaves the same in Octave) ----
outfile = 'report_manuscript_numbers.txt';
doecho  = true;
if mod(numel(varargin),2) ~= 0
    error('report_manuscript_numbers:args', ...
          'Options must be given as name/value pairs.');
end
for k = 1:2:numel(varargin)
    name = varargin{k};
    val  = varargin{k+1};
    if ~ischar(name)
        error('report_manuscript_numbers:args','Option names must be char.');
    end
    switch lower(name)
        case 'outfile'
            if ~ischar(val)
                error('report_manuscript_numbers:args', ...
                      '''outfile'' must be a char array ('''' for none).');
            end
            outfile = val;
        case 'echo'
            if ~(islogical(val) && isscalar(val))
                error('report_manuscript_numbers:args', ...
                      '''echo'' must be true or false.');
            end
            doecho = val;
        otherwise
            error('report_manuscript_numbers:args', ...
                  'Unknown option ''%s''. Valid: ''outfile'', ''echo''.',name);
    end
end

% ---------- re-entry guard ----------------------------------------------
% SQDG_all_figures calls its OWN subfunction of this name, so this can
% never recurse as the file stands.  The guard is here in case that
% subfunction is ever removed, in which case the call below would resolve
% back to this file: without it that would recurse until the stack filled.
persistent BUSY
if isempty(BUSY), BUSY = false; end
if BUSY
    error('report_manuscript_numbers:reentered', ...
         ['This function called itself.  SQDG_all_figures no longer has\n' ...
          'its own report_manuscript_numbers subfunction, so its\n' ...
          '''report'' option resolves back to this file.  Run\n' ...
          'SQDG_all_figures(''groups'',{},''save'',false) directly, or\n' ...
          'restore the subfunction.']);
end

% ---------- locate the file that holds the numerics ----------------------
whereis = which('SQDG_all_figures');
if isempty(whereis)
    error('report_manuscript_numbers:missingScript', ...
         ['SQDG_all_figures.m was not found on the path.\n' ...
          'Put SQDG_all_figures.m in this folder (or run addpath on the\n' ...
          'folder that holds it) and call this function again.  All of the\n' ...
          'numerics live in that file; this one only drives it.']);
end

% ---------- provenance header -------------------------------------------
if exist('OCTAVE_VERSION','builtin') == 5
    plat = sprintf('GNU Octave %s',version());
else
    plat = sprintf('MATLAB %s',version());
end
d = dir(whereis);
if isempty(d)
    srcstamp = whereis;
else
    srcstamp = sprintf('%s  (%d bytes, modified %s)',whereis,d(1).bytes,d(1).date);
end

hdr = sprintf([ ...
    '==============================================================\n' ...
    ' Numbers quoted in the revised manuscript and Supplementary Material\n' ...
    ' The Skew-q-Dichotomized Gaussian model\n' ...
    ' F. Miceli & F. Montani, Biological Cybernetics (second revision)\n' ...
    '--------------------------------------------------------------\n' ...
    ' generated : %s\n' ...
    ' platform  : %s\n' ...
    ' numerics  : %s\n' ...
    '==============================================================\n'], ...
    datestr(now,'yyyy-mm-dd HH:MM:SS'), plat, srcstamp);

% ---------- run the report, capturing everything it prints ---------------
% 'groups',{} makes no figures; 'save',false exports nothing.
cmd = 'SQDG_all_figures(''groups'',{},''save'',false,''report'',true);';
BUSY = true;
try
    body = evalc(cmd);
catch err
    BUSY = false;
    error('report_manuscript_numbers:failed', ...
         ['SQDG_all_figures failed while producing the report.\n' ...
          'Original error (%s): %s'],err.identifier,err.message);
end
BUSY = false;

txt = [hdr body];

% ---------- echo ---------------------------------------------------------
if doecho
    fprintf('%s',txt);
end

% ---------- write --------------------------------------------------------
if ~isempty(outfile)
    fid = fopen(outfile,'w');
    if fid < 0
        error('report_manuscript_numbers:cannotWrite', ...
              'Could not open ''%s'' for writing.',outfile);
    end
    fprintf(fid,'%s',txt);     % '%s', never the text as a format string
    fclose(fid);
    if doecho
        fprintf('\nReport written to %s\n',outfile);
    end
end

if nargout > 0
    out = txt;
end

end
