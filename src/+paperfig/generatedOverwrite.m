function enabled = generatedOverwrite()
%GENERATEDOVERWRITE Return the replacement policy for derived figure files.

setting = strtrim(string(getenv('PAPERFIG_OVERWRITE')));
if setting == ""
    enabled = true;
elseif setting == "0"
    enabled = false;
elseif setting == "1"
    enabled = true;
else
    error('paperfig:InvalidOverwriteSetting', ...
        'PAPERFIG_OVERWRITE must be unset, 0, or 1.');
end
end
