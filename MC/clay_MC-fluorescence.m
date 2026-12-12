%% Fluorescence transport in Premo polymer clay
% MCmatlab model for 400 nm excitation and 440 nm fluorescence transport.
% Optical properties are read from IAD-derived spectra (mm^-1) and converted
% to MCmatlab units (cm^-1). The model reports boundary escape, not detector counts.
clearvars;
MCmatlab.closeMCmatlabFigures();

%% INPUTS -- edit these for each sample
sample = '3mm_60min';
thickness_mm = 2.433;          % measured thickness (mm)
n_clay = 1.54;                 % ASSUMED
scattering_g = 0.80;          % ASSUMED
QY_effective = 0.01;          % effective yield, not measured
excitation_nm = 400;
emission_nm = 440;           % emission wavelength
emissionPeak_nm = 440;       % assumed emission peak
emission_FWHM_nm = 65;       % assumed emission FWHM
illumination_radius_cm = 0.075; % Gaussian beam radius (0.75 mm)
lateral_width_cm = 2.40;  % 24 mm simulation width

% Use corresponding IAD-derived optical property CSV for each condition
scriptFolder = fileparts(mfilename('fullpath'));
spectralFile = fullfile(scriptFolder, 'IAD_MCmatlab_spectra', 'clay_3mm_60min_IAD_model_ready.csv');

%% Input checks
assert(thickness_mm>0 && n_clay>=1 && scattering_g>=-1 && scattering_g<1);
assert(QY_effective>=0 && QY_effective<=1);
opticalData = readtable(spectralFile);
assert(all(diff(opticalData.wavelength_nm)>0), ...
  'Wavelengths in the optical CSV must be strictly increasing.');
assert(all(opticalData.mua_per_mm>=0) && all(opticalData.musp_per_mm>=0), ...
  'IAD coefficients must be nonnegative.');
assert(all([excitation_nm,emission_nm]>=min(opticalData.wavelength_nm)) && ...
       all([excitation_nm,emission_nm]<=max(opticalData.wavelength_nm)), ...
  'Both simulation wavelengths must lie within the IAD CSV range.');

fprintf('\n%s | excitation %g nm -> emission %g nm\n', sample,excitation_nm,emission_nm);
for lam = [excitation_nm emission_nm]
  mua_mm = interp1(opticalData.wavelength_nm,opticalData.mua_per_mm,lam,'linear');
  musp_mm = interp1(opticalData.wavelength_nm,opticalData.musp_per_mm,lam,'linear');
  fprintf('lambda %g nm: mua %.4f /mm, musprime %.4f /mm, mus %.4f /mm\n', ...
    lam,mua_mm,musp_mm,musp_mm/(1-scattering_g));
end
fprintf('Optical coefficients read from %s (interpolated only if necessary).\n', spectralFile);

%% GEOMETRY
% Air above and below the clay slab; z is positive into the sample.
air_margin_cm = 0.03;
zFront = air_margin_cm;
zBack = zFront + thickness_mm/10;
model = MCmatlab.model;
model.G.Lx = lateral_width_cm;
model.G.Ly = lateral_width_cm;
model.G.Lz = zBack + air_margin_cm;

% Maintain approximately the same lateral voxel size
model.G.nx = round(80 * lateral_width_cm / 1.20);
model.G.ny = round(80 * lateral_width_cm / 1.20);
model.G.nz = 120;
model.G.geomFunc = @geometryDefinition;
model.G.geomFuncParams = {thickness_mm/10, zFront};
model.G.mediaPropertiesFunc = @mediaPropertiesFunc;
model.G.mediaPropParams = {spectralFile, scattering_g, QY_effective, ...
                          n_clay, emissionPeak_nm, emission_FWHM_nm};

%% Excitation photon transport
model.MC.wavelength = excitation_nm;
model.MC.simulationTimeRequested = 0.3;
model.MC.nExamplePaths = 50;
model.MC.useAllCPUs = true;
model.MC.matchedInterfaces = false;
model.MC.boundaryType = 1;
model.MC.lightSource.sourceType = 4;
model.MC.lightSource.focalPlaneIntensityDistribution.radialDistr = 1;
model.MC.lightSource.focalPlaneIntensityDistribution.radialWidth = illumination_radius_cm;
model.MC.lightSource.angularIntensityDistribution.radialDistr = 0;
model.MC.lightSource.angularIntensityDistribution.radialWidth = 0;
model.MC.lightSource.xFocus = 0;
model.MC.lightSource.yFocus = 0;
model.MC.lightSource.zFocus = zFront;
model.MC.lightSource.theta = 0;
model.MC.lightSource.phi = 0;
model.MC.useLightCollector = false;

fprintf('Running excitation MC...\n');
model = runMonteCarlo(model);

%% Fluorescence photon transport
model.FMC.wavelength = emission_nm;
model.FMC.simulationTimeRequested = 0.3;
model.FMC.nExamplePaths = 50;
model.FMC.useAllCPUs = true;
model.FMC.matchedInterfaces = false;
model.FMC.boundaryType = 1;
model.FMC.useLightCollector = false;

fprintf('Running fluorescence MC...\n');
model = runMonteCarlo(model,'fluorescence');

%% Save results
model = plot(model,'MC');
model = plot(model,'FMC');
outputName = sprintf('results_%s_%dto%d_width%gmm.mat', ...
    sample, excitation_nm, emission_nm, lateral_width_cm*10);
save(fullfile(scriptFolder,outputName),'model','-v7.3');
fprintf('Saved %s\n',outputName);
fprintf('Reminder: g, n, QY, beam geometry, and intrinsic emission spectrum are assumptions.\n');

%% Slab geometry
function M = geometryDefinition(X,Y,Z,parameters)
  thickness_cm = parameters{1};
  zFront = parameters{2};
  M = ones(size(X));
  M(Z>=zFront & Z<zFront+thickness_cm) = 2;
end

%% Optical properties
function mediaProperties = mediaPropertiesFunc(parameters)
  spectralFile = parameters{1};
  g = parameters{2};
  effectiveQY = parameters{3};
  n_clay = parameters{4};
  emissionPeak = parameters{5};
  emissionFWHM = parameters{6};

  spec = readtable(spectralFile);
  mediaProperties = MCmatlab.mediumProperties;
  mediaProperties(1).name = 'Air';
  mediaProperties(1).mua = 1e-8;
  mediaProperties(1).mus = 1e-8;
  mediaProperties(1).g = 0;
  mediaProperties(1).n = 1.0;

  mediaProperties(2).name = 'Premo clay (effective uniform fluorophore)';
  mediaProperties(2).mua = @muaAtWavelength;
  mediaProperties(2).mus = @musAtWavelength;
  mediaProperties(2).g = g;
  mediaProperties(2).n = n_clay;
  mediaProperties(2).QY = effectiveQY;
  mediaProperties(2).ES = @(lambda) exp(-4*log(2)*((lambda-emissionPeak)./emissionFWHM).^2);

  function mua_cm = muaAtWavelength(lambda)
    mua_cm = 10*interp1(spec.wavelength_nm,spec.mua_per_mm,lambda,'linear');
  end
  function mus_cm = musAtWavelength(lambda)
    musp_cm = 10*interp1(spec.wavelength_nm,spec.musp_per_mm,lambda,'linear');
    mus_cm = musp_cm/(1-g);
  end
end
