function paths = export(fig, stem, options)
%EXPORT Export a figure to configured full, preview, or diagnostic paths.

arguments
    fig (1,1) matlab.ui.Figure
    stem (1,1) string
    options.Root (1,1) string = ""
    options.Kind (1,1) string {mustBeMember(options.Kind, ["line", "mixed"])} = "line"
    options.ValidForExport (1,1) logical = true
    options.Overwrite (1,1) logical = paperfig.generatedOverwrite()
    options.WriteFunction (1,1) function_handle = @exportgraphics
    options.MoveFunction (1,1) function_handle = @movefile
end

mustBeValidStem(stem);
s = paperfig.style();
root = char(options.Root);
if isempty(root)
    root = defaultRoot();
end
if ~options.ValidForExport
    diagnosticDir = fullfile(root, 'diagnostics');
    ensureDirectory(diagnosticDir);
    target = fullfile(diagnosticDir, char(stem + ".png"));
    assertWritable(target, options.Overwrite);
    ensureDirectory(root);
    stagingDir = tempname(root);
    mkdir(stagingDir);
    cleanupStaging = onCleanup(@() removeDirectory(stagingDir));
    stagedTarget = fullfile(stagingDir, fileName(target));
    options.WriteFunction(fig, stagedTarget, 'Resolution', s.Export.PreviewDpi, ...
        'BackgroundColor', 'white');
    commitStagedArtifacts({stagedTarget}, {target}, options.Overwrite, ...
        stagingDir, options.MoveFunction);
    clear cleanupStaging
    paths = struct('Diagnostic', target);
    return
end

report = paperfig.validate(fig);
if ~report.Valid
    error('paperfig:InvalidFigure', '%s', strjoin(report.Issues, '; '));
end

paths = publicationPaths(root, stem, options.Kind);
targets = struct2cell(paths);
cellfun(@(pathValue) assertWritable(pathValue, options.Overwrite), targets);
ensureDirectory(root);
stagingDir = tempname(root);
mkdir(stagingDir);
cleanupStaging = onCleanup(@() removeDirectory(stagingDir));
stageTargets = cellfun(@(pathValue) fullfile(stagingDir, ...
    fileName(pathValue)), targets, 'UniformOutput', false);
writeStagedArtifacts(fig, stageTargets, options.Kind, s, options.WriteFunction);
commitStagedArtifacts(stageTargets, targets, options.Overwrite, stagingDir, ...
    options.MoveFunction);
clear cleanupStaging

    function value = defaultRoot()
        packageDir = fileparts(mfilename('fullpath'));
        projectRoot = fileparts(fileparts(packageDir));
        value = fullfile(projectRoot, 'output', 'figures');
    end

    function mustBeValidStem(value)
        if isempty(regexp(value, '^FIG[0-9]{2}_[A-Za-z0-9_]+$', 'once'))
            error('paperfig:InvalidStem', ...
                'Stem must match FIG followed by two digits and an underscore name.');
        end
    end

end

function paths = publicationPaths(root, stem, kind)
publicationDir = fullfile(root, 'manuscript', 'full');
previewDir = fullfile(root, 'manuscript', 'preview');
ensureDirectory(publicationDir);
ensureDirectory(previewDir);
paths = struct('Pdf', fullfile(publicationDir, char(stem + ".pdf")), ...
    'Preview', fullfile(previewDir, char(stem + ".png")));
if kind == "mixed"
    paths.Tiff = fullfile(publicationDir, char(stem + ".tif"));
end
end

function writeStagedArtifacts(fig, targets, kind, style, writeFunction)
writeFunction(fig, targets{1}, 'ContentType', contentType(kind), ...
    'BackgroundColor', 'white');
writeFunction(fig, targets{2}, 'Resolution', style.Export.PreviewDpi, ...
    'BackgroundColor', 'white');
if kind == "mixed"
    writeFunction(fig, targets{3}, 'Resolution', style.Export.MixedDpi, ...
        'BackgroundColor', 'white');
end
end

function value = contentType(kind)
value = 'vector';
if kind == "mixed"
    value = 'auto';
end
end

function commitStagedArtifacts(staged, targets, overwrite, stagingDir, moveFunction)
backupDir = [stagingDir '_backup'];
mkdir(backupDir);
backups = cell(size(targets));
backedUp = false(size(targets));
committed = false(size(targets));
try
    for k = 1:numel(targets)
        assertWritable(targets{k}, overwrite);
        if isfile(targets{k})
            backups{k} = fullfile(backupDir, sprintf('%03d_%s', k, ...
                fileName(targets{k})));
            moveOrThrow(targets{k}, backups{k}, moveFunction);
            backedUp(k) = true;
        end
    end
    for k = 1:numel(targets)
        moveOrThrow(staged{k}, targets{k}, moveFunction);
        committed(k) = true;
    end
catch cause
    [rollbackComplete, rollbackMessages] = rollbackArtifacts(staged, ...
        targets, backups, committed, backedUp, moveFunction);
    if rollbackComplete
        removeDirectory(backupDir);
        rethrow(cause)
    end
    recovery = MException('paperfig:ExportRollbackFailed', ...
        ['Export commit failed and rollback was incomplete. Backups are ' ...
        'retained at %s. Recovery errors: %s'], backupDir, ...
        strjoin(rollbackMessages, '; '));
    recovery = addCause(recovery, cause);
    throw(recovery)
end
removeDirectory(backupDir);
end

function [complete, messages] = rollbackArtifacts(staged, targets, backups, ...
        committed, backedUp, moveFunction)
complete = true;
messages = strings(0, 1);
for k = find(committed).'
    if isfile(targets{k})
        [moved, message] = tryMove(targets{k}, staged{k}, moveFunction);
        if ~moved
            complete = false;
            messages(end+1) = "remove committed artifact: " + string(message); %#ok<AGROW>
        end
    end
end
for k = find(backedUp).'
    if isfile(backups{k})
        [moved, message] = tryMove(backups{k}, targets{k}, moveFunction);
        if ~moved
            complete = false;
            messages(end+1) = "restore backup: " + string(message); %#ok<AGROW>
        end
    end
end
end

function [moved, message] = tryMove(source, destination, moveFunction)
try
    [moved, message] = moveFunction(source, destination);
catch cause
    moved = false;
    message = cause.message;
end
end

function moveOrThrow(source, destination, moveFunction)
[moved, message] = moveFunction(source, destination);
if ~moved
    error('paperfig:ExportCommitFailed', '%s', message);
end
end

function ensureDirectory(pathValue)
if ~exist(pathValue, 'dir')
    mkdir(pathValue);
end
end

function assertWritable(pathValue, overwrite)
if isfile(pathValue) && ~overwrite
    error('paperfig:FileExists', 'Refusing to overwrite %s.', pathValue);
end
end

function removeDirectory(pathValue)
if exist(pathValue, 'dir')
    rmdir(pathValue, 's');
end
end

function value = fileName(pathValue)
[~, name, extension] = fileparts(pathValue);
value = [name, extension];
end
