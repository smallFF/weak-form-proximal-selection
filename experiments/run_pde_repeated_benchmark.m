function result = run_pde_repeated_benchmark(config, options)
%RUN_PDE_REPEATED_BENCHMARK Paired methods over independent PDE noise draws.
%
% The independent replicate is one complete Gaussian noise field.  Within a
% PDE and replicate, all methods receive the same weak matrix, target, row
% subset, scaling, candidate library, and model-selection rule.

arguments
    config (1,1) struct
    options.WriteArtifacts (1,1) logical = true
    options.OutputRoot (1,1) string = ""
    options.Overwrite (1,1) logical = false
end

root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
addpath(fullfile(root, 'src'));
addpath(fileparts(mfilename('fullpath')));
validate_config(config);

systems = prepare_systems();
n_systems = numel(systems);
n_methods = numel(config.method_names);
n_trials = config.num_trials;
raw_shape = [n_systems,n_methods,n_trials];
raw = struct('precision',nan(raw_shape),'recall',nan(raw_shape), ...
    'f1',nan(raw_shape),'exact_support',nan(raw_shape), ...
    'coefficient_error',nan(raw_shape),'solver_time',nan(raw_shape), ...
    'selected_parameter',nan(raw_shape),'converged',false(raw_shape), ...
    'weak_rows_available',nan(n_systems,n_trials));

for system_index = 1:n_systems
    system = systems(system_index);
    fprintf('[PDE %s] clean simulation ready\n',system.name);
    for trial = 1:n_trials
        seed = config.trial_seeds(trial) + 10000*system_index;
        stream = RandStream('mt19937ar','Seed',seed);
        noisy = system.clean + config.noise_fraction * ...
            std(system.clean(:)) * randn(stream,size(system.clean));
        [A_total,b_total] = system.weak_builder(noisy);
        raw.weak_rows_available(system_index,trial) = size(A_total,1);
        rows = paired_row_indices(size(A_total,1), ...
            config.regression_rows, seed+500000);
        A = A_total(rows,:);
        b = b_total(rows);

        for method_index = 1:n_methods
            [method,grid] = method_spec( ...
                config.method_names(method_index),config);
            method_clock = tic;
            path = solve_sparse_path(A,b,method,grid, ...
                max_iter=config.max_iter, ...
                rel_tol=config.relative_tolerance, ...
                step_safety=config.step_safety, ...
                debias=true, ...
                zero_tolerance=config.support_tolerance);
            raw.solver_time(system_index,method_index,trial) = ...
                toc(method_clock);
            metrics = evaluate_sparse_model( ...
                path.xi,system.truth,config.support_tolerance);
            for field = ["precision","recall","f1", ...
                    "coefficient_error"]
                raw.(field)(system_index,method_index,trial) = ...
                    metrics.(field);
            end
            raw.exact_support(system_index,method_index,trial) = ...
                double(metrics.exact_support);
            raw.selected_parameter(system_index,method_index,trial) = ...
                path.selected_parameter;
            raw.converged(system_index,method_index,trial) = ...
                path.converged(path.selected_index);
        end
        fprintf('  replicate %d/%d (seed %d)\n',trial,n_trials,seed);
    end
end

summary = struct();
for field = ["precision","recall","f1","coefficient_error","solver_time"]
    summary.(field) = summarize_replicates(raw.(field),3);
end
summary.exact_support = summarize_binary_replicates(raw.exact_support,3);

result = struct('config',config,'systems',systems,'raw',raw, ...
    'summary',summary,'artifacts',struct());
if options.WriteArtifacts
    result.artifacts = write_artifacts(result,options.OutputRoot, ...
        options.Overwrite);
end
end

function validate_config(config)
required = {'profile','system_names','noise_fraction','method_names', ...
    'num_trials','trial_seeds','regression_rows'};
missing = required(~isfield(config,required));
if ~isempty(missing)
    error('run_pde_repeated_benchmark:MissingConfig', ...
        'Missing fields: %s.',strjoin(missing,', '));
end
if config.num_trials < 2 || ...
        numel(unique(config.trial_seeds)) ~= config.num_trials
    error('run_pde_repeated_benchmark:InvalidReplicates', ...
        'At least two unique independent noise seeds are required.');
end
end

function systems = prepare_systems()
[burgers_clean,burgers_builder] = prepare_burgers();
[ks_clean,ks_builder] = prepare_ks();
systems = struct( ...
    'name',{'Burgers','Kuramoto--Sivashinsky'}, ...
    'clean',{burgers_clean,ks_clean}, ...
    'truth',{[0;0.1;-1;0;0],[0;-1;0;-1;-1;0;0]}, ...
    'feature_names',{{'u_x','u_{xx}','u u_x','u','u^2'}, ...
        {'u_x','u_{xx}','u_{xxx}','u_{xxxx}','u u_x','u','u^2'}}, ...
    'weak_builder',{burgers_builder,ks_builder});
end

function [clean,builder] = prepare_burgers()
nu = 0.1; L = 16; nx = 256;
x = linspace(-L/2,L/2,nx+1); x(end)=[];
dx = x(2)-x(1); time = 0:0.05:10; dt = time(2)-time(1);
u0 = exp(-(x+2).^2).';
k = (2*pi/L)*[0:nx/2-1 -nx/2:-1].';
rhs = @(~,u) real(ifft(-1i*k.*fft(0.5*u.^2) - nu*k.^2.*fft(u)));
ode_options = odeset('RelTol',1e-10,'AbsTol',1e-10);
[~,clean_t] = ode45(rhs,time,u0,ode_options);
clean = clean_t.';

m_x=40; m_t=25; p=8;
x_grid=(-m_x:m_x)*dx; t_grid=(-m_t:m_t)*dt;
phi=@(y,R,q)(1-(y/R).^2).^q;
dphi=@(y,R,q)-2*q*y/R^2.*(1-(y/R).^2).^(q-1);
d2phi=@(y,R,q)2*q/R^2*(1-(y/R).^2).^(q-2).* ...
    ((2*q-1)*(y/R).^2-1);
phi_x=phi(x_grid,m_x*dx,p).';
d1phi_x=dphi(x_grid,m_x*dx,p).';
d2phi_x=d2phi(x_grid,m_x*dx,p).';
phi_t=phi(t_grid,m_t*dt,p).';
d1phi_t=dphi(t_grid,m_t*dt,p).';
kernels={phi_x*phi_t',phi_x*d1phi_t', ...
    d1phi_x*phi_t',d2phi_x*phi_t'};
builder=@(data) build_burgers_weak(data,m_x,kernels);
end

function [A,b] = build_burgers_weak(data,m_x,kernels)
padded=padarray(data,[m_x,0],'circular','both');
k00=kernels{1}; kt=kernels{2}; kx=kernels{3}; kxx=kernels{4};
bmat=conv2(padded,kt,'valid');
gux=conv2(padded,kx,'valid');
guxx=conv2(padded,kxx,'valid');
guux=0.5*conv2(padded.^2,kx,'valid');
gu=conv2(padded,k00,'valid');
gu2=conv2(padded.^2,k00,'valid');
b=bmat(:); A=[gux(:),guxx(:),guux(:),gu(:),gu2(:)];
end

function [clean,builder] = prepare_ks()
Lx=32*pi; nx=256; x=(Lx/nx)*(0:nx-1)';
k=[0:nx/2-1 0 -nx/2+1:-1]'*(2*pi/Lx);
dt=0.25; time=0:dt:100; nt=numel(time);
u=cos(x/16).*(1+sin(x/16));
linear=k.^2-k.^4; E=exp(dt*linear); E2=exp(dt*linear/2);
M=16; r=exp(1i*pi*((1:M)-0.5)/M);
LR=dt*linear(:,ones(M,1))+r(ones(nx,1),:);
Q=dt*real(mean((exp(LR/2)-1)./LR,2));
f1=dt*real(mean((-4-LR+exp(LR).*(4-3*LR+LR.^2))./LR.^3,2));
f2=dt*real(mean((2+LR+exp(LR).*(-2+LR))./LR.^3,2));
f3=dt*real(mean((-4-3*LR-LR.^2+exp(LR).*(4-LR))./LR.^3,2));
clean_space_time=zeros(nx,nt); clean_space_time(:,1)=u; g=-0.5i*k;
for index=1:nt-1
    Nu=g.*fft(u.^2); a=E2.*fft(u)+Q.*Nu;
    Na=g.*fft(real(ifft(a)).^2); b=E2.*fft(u)+Q.*Na;
    Nb=g.*fft(real(ifft(b)).^2); c=E2.*a+Q.*(2*Nb-Nu);
    Nc=g.*fft(real(ifft(c)).^2);
    uhat=E.*fft(u)+f1.*Nu+2*f2.*(Na+Nb)+f3.*Nc;
    u=real(ifft(uhat)); clean_space_time(:,index+1)=u;
end
clean=clean_space_time.';

m_x=28; m_t=20; p=8; dx=x(2)-x(1);
x_grid=(-m_x:m_x)*dx; t_grid=(-m_t:m_t)*dt;
[phi_x,dxs]=compactPolynomialTestFunction(x_grid,m_x,dx,p,4);
[phi_t,dts]=compactPolynomialTestFunction(t_grid,m_t,dt,p,1);
kernels={phi_t'*phi_x,dts(2,:)'*phi_x, ...
    phi_t'*dxs(2,:),phi_t'*dxs(3,:), ...
    phi_t'*dxs(4,:),phi_t'*dxs(5,:)};
builder=@(data) build_ks_weak(data,m_x,kernels);
end

function [A,b] = build_ks_weak(data,m_x,kernels)
padded=padarray(data,[0,m_x],'circular','both');
k00=kernels{1}; kt=kernels{2}; kx=kernels{3}; kxx=kernels{4};
kxxx=kernels{5}; kxxxx=kernels{6};
bmat=conv2(padded,kt,'valid');
gux=conv2(padded,kx,'valid'); guxx=conv2(padded,kxx,'valid');
guxxx=conv2(padded,kxxx,'valid'); guxxxx=conv2(padded,kxxxx,'valid');
guux=conv2(0.5*padded.^2,kx,'valid');
gu=conv2(padded,k00,'valid'); gu2=conv2(padded.^2,k00,'valid');
b=bmat(:);
A=[gux(:),guxx(:),guxxx(:),guxxxx(:),guux(:),gu(:),gu2(:)];
end

function [method,grid] = method_spec(name,config)
switch name
    case "Weak SINDy"
        method=struct('name',char(name),'solver','STLS','penalty','');
        grid=config.stls_parameter_grid;
    case "SR3-L0"
        method=struct('name',char(name),'solver','SR3','penalty','L0', ...
            'relaxation',config.sr3_relaxation);
        grid=config.sr3_parameter_grid;
    case "L1"
        method=struct('name',char(name),'solver','PG','penalty','L1');
        grid=config.pg_parameter_grid;
    case "ArcTan"
        method=struct('name',char(name),'solver','PG','penalty','ArcTan');
        grid=config.pg_parameter_grid;
    otherwise
        error('run_pde_repeated_benchmark:UnknownMethod', ...
            'Unknown method %s.',name);
end
end

function artifacts = write_artifacts(result,output_root,overwrite)
benchmark_dir=fileparts(mfilename('fullpath'));
if strlength(output_root)==0
    output_root=fullfile(benchmark_dir,'results','pde_recovery', ...
        char(result.config.profile));
end
output_root=char(output_root);
if ~exist(output_root,'dir'), mkdir(output_root); end
mat_path=fullfile(output_root,'replicate_metrics.mat');
csv_path=fullfile(output_root,'replicate_metrics.csv');
aggregate_path=fullfile(output_root,'aggregate_metrics.csv');
if ~overwrite && any(isfile({mat_path,csv_path,aggregate_path}))
    error('run_pde_repeated_benchmark:ArtifactsExist', ...
        'Refusing to overwrite existing PDE benchmark artifacts.');
end
config=result.config;
raw=result.raw;
summary=result.summary;
save(mat_path,'config','raw','summary','-v7.3');
writetable(replicate_table(result),csv_path);
writetable(aggregate_table(result),aggregate_path);
fig=pde_repeated_benchmark_figure(result);
valid_figure=all(isfinite(result.raw.f1),'all') && ...
    all(isfinite(result.raw.coefficient_error),'all');
paths=paperfig.export(fig,'FIG13_pde_repeated_noise', ...
    Root=fullfile(output_root,'figures'),Kind="line", ...
    Overwrite=overwrite,ValidForExport=valid_figure);
close(fig);
artifacts=struct('Mat',mat_path,'Csv',csv_path,'AggregateCsv',aggregate_path, ...
    'FigurePdf',paths.Pdf,'FigurePreview',paths.Preview);
end

function output = replicate_table(result)
systems=string({result.systems.name}); methods=result.config.method_display_names;
n_s=numel(systems); n_m=numel(methods); n_t=result.config.num_trials;
[si,mi,ti]=ndgrid(1:n_s,1:n_m,1:n_t);
output=table(systems(si(:)).',methods(mi(:)).', ...
    result.config.trial_seeds(ti(:)).', ...
    result.raw.f1(:),result.raw.exact_support(:), ...
    result.raw.coefficient_error(:),result.raw.solver_time(:), ...
    result.raw.selected_parameter(:),result.raw.converged(:), ...
    'VariableNames',{'System','Method','NoiseSeed','F1','ExactSupport', ...
    'CoefficientError','SolverTime','SelectedParameter','Converged'});
end

function output = aggregate_table(result)
systems=string({result.systems.name}); methods=result.config.method_display_names;
[si,mi]=ndgrid(1:numel(systems),1:numel(methods));
output=table(systems(si(:)).',methods(mi(:)).', ...
    metric(result.summary.f1.mean,si,mi), ...
    metric(result.summary.f1.ci95,si,mi), ...
    metric(result.summary.exact_support.mean,si,mi), ...
    metric(result.summary.exact_support.lower,si,mi), ...
    metric(result.summary.exact_support.upper,si,mi), ...
    metric(result.summary.coefficient_error.mean,si,mi), ...
    metric(result.summary.coefficient_error.ci95,si,mi), ...
    'VariableNames',{'System','Method','F1Mean','F1CI95', ...
    'ExactSupportMean','ExactSupportCI95Lower','ExactSupportCI95Upper', ...
    'CoefficientErrorMean','CoefficientErrorCI95'});
end

function values = metric(array,si,mi)
values=nan(numel(si),1);
for index=1:numel(si), values(index)=array(si(index),mi(index),1); end
end
