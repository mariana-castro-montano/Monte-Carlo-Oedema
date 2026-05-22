clc; clear; close all;

%% Optical properties and layer thicknesses

lambda = [970,1050,1200,1450];  % wavelengths (nm)

% Layer thicknesses (mm)
t_epidermis  = 0.05;                                     
t_dermis   = 1.15;                               
t_adipose = 3.0;

layers = [t_epidermis, t_dermis, t_adipose];  % mm
nLayers = length(layers); 
layerNames = {'Epidermis', 'Dermis', 'Adipose'};  
zBound = [0, cumsum(layers)];                                      % Layer boundaries along z-axis (top = 0)
total_depth = sum(layers);

% Optical properties
% 5. 25%  Epidermis - 70% Dermis (Normal skin and Mild oedema)
tissues = struct( ...
    'Epidermis', struct('mu_a',[0.2089, 0.1594, 0.1224, 0.7202],'mu_s',[32.2840, 29.0520, 26.3591, 31.6228],'g',[0.9, 0.9, 0.9, 0.9]), ...
    'Dermis', struct('mu_a',[0.0371, 0.0253, 0.0722, 1.8723],'mu_s',[14.5558, 13.3459, 16.7380, 21.8403],'g',[0.9, 0.9, 0.9, 0.9]), ...
    'Adipose', struct('mu_a',[0.0394, 0.0278, 0.1609, 1.0998],'mu_s',[9.4190, 8.7506, 7.9280, 7.5938],'g',[0.9, 0.9, 0.9, 0.9]) );

% --- Build property matrices automatically ---
mu_a = zeros(nLayers, numel(lambda));
mu_s = zeros(nLayers, numel(lambda));
g    = zeros(nLayers, numel(lambda));

for i = 1:nLayers
    t = tissues.(layerNames{i});
    mu_a(i,:) = t.mu_a;
    mu_s(i,:) = t.mu_s;
    g(i,:)    = t.g;
end

% Refractive indices (tissue and external air)
ni = 1.4;                                                          % tissue
nt = 1.0;                                                          % air

% Detector geometry (reflectance) 
detector_offset_R = 0.6;                                              % mm source-detector separation distance 
det_radiusR = 0.3;
det_radius2R = det_radiusR^2;
mirror_offset = 0.5;
launch_height = 0.2;
%% Photon initialization and random walk

% Simulation parameters
N_photons = 1e7;                                                   % number of photons 
rad1 = 1.0;                                                        % mm - Gaussian radius (1/e)
rr_threshold = 1e-4;                                               % russian roulette weight threshold
rr_p = 0.1;                                                        % russian roulette survival probability
% once a photon's weight drops below 1e-4, it only has 10% chance to survive

% z-fluence bins
nbinsZ = 200;
zBins = linspace(0, total_depth, nbinsZ);
dz = zBins(2)-zBins(1);                                            % mm

% x-fluence bins
xMax = 20; 
nbinsX = 200;
xBins = linspace(-xMax, xMax, nbinsX);
dx = xBins(2) - xBins(1);

rng(0);

%% Results
Reflectance = zeros(1, length(lambda));
Absorbance = zeros(1, length(lambda));

disp('Layer boundaries (mm):'); disp(zBound);
%% Main loop
for iw = 1:length(lambda)
    wl = lambda(iw);
    fprintf('\nSimulating %d nm...\n', wl);
    
    mua_layer = mu_a(:, iw);
    mus_layer = mu_s(:, iw);
    g_layer_all = g(:, iw);

    fluence_z = zeros(1, nbinsZ);
    fluence_xz = single(zeros(nbinsX, nbinsZ));                    % heatmap
    fluence_xz_reflect = single(zeros(nbinsX, nbinsZ));            % top detector
    fluence_xz_trans   = single(zeros(nbinsX, nbinsZ));            % bottom detector
    fluence_xz_temp = single(zeros(nbinsX, nbinsZ));               % temporary for current photon

    top_weight_sum = 0;
    bottom_weight_sum = 0;
    abs_weight_sum = 0;
    storeMaxDepth = true;                                          % set false to disable storing all
    maxDepth_all = zeros(1, N_photons);
    pathLength_all = zeros(1, N_photons);   

    for p = 1:N_photons
        % progress update every 10%
        if mod(p, N_photons/10) == 0
            percentDone = (p / N_photons) * 100;
            fprintf('  %2d%%', round(percentDone));
        end

        % 6-around-1 source photon launch: pick one of 6 source fibers on a ring
        theta_fibers = (0:5) * 2*pi/6;         % 6 fiber center angles
        j = randi(6);                          % choose random source fiber
        % jitter inside the chosen source fiber core (uniform disk)
        r_jit = det_radiusR * sqrt(rand);      % jitter radius within fiber core
        phi_jit = 2*pi*rand;
        xf = detector_offset_R * cos(theta_fibers(j)) + r_jit * cos(phi_jit);
        y = detector_offset_R * sin(theta_fibers(j)) + r_jit * sin(phi_jit);
        x = xf + mirror_offset;
        z = -launch_height;                                  % launch at surface
        ux = single(0); uy = single(0); uz = single(1);   % initial direction straight down
        w = 0.97*(1 - ((ni-nt)/(ni+nt))^2);          % front reflection (same as before)

        % Initialise photon max depth and path length trackers
        curr_max_z = z;                                            % start at launch z
        curr_path_length = 0;                                      % accumulate step sizes

        % Photon alive
        alive = true;
        layeri = 1; stepCounter = 0; maxSteps = 1e5;               % start in top skin

        fluence_xz_temp(:) = 0;                                    % reset per photon
        pdetected = 0;
        while alive
            stepCounter = stepCounter + 1;
            if stepCounter > maxSteps, break; end                  % kill photon to avoid infinite loop

            mua = mua_layer(layeri);
            mus = mus_layer(layeri);
            g0 = g_layer_all(layeri);
            mut = mua + mus; if mut<=0, mut=1e-12; end             % avoid division by 0

            % Step size
            stepSize = -log(rand)/mut;
            % update path length
            curr_path_length = curr_path_length + stepSize;
            % update max depth reached
            if z > curr_max_z
                curr_max_z = z;
            end

            % Distance to boundary
            if uz > 0
                zBoundary = zBound(layeri+1);
                distanceToBoundary = (zBoundary - z)/uz;
            elseif uz < 0
                zBoundary = zBound(layeri);
                distanceToBoundary = (zBoundary - z)/uz;
            else
                distanceToBoundary = inf;
            end

            % Step truncated by boundary
            if stepSize > distanceToBoundary
                x = x + distanceToBoundary*ux;
                y = y + distanceToBoundary*uy;
                z = z + distanceToBoundary*uz;

                % Boundary handling
                if z <= 0                                          % TOP EXIT - REFLECTANCE
                    if (x^2 + y^2) <= det_radius2R
                        top_weight_sum = top_weight_sum + w;       % accumulate reflected energy
                        pdetected = 1;                             % reflectance detector
                    end
                    alive = false;
                elseif z >= total_depth
                    alive = false; % just terminate photons at bottom
                else
                    % Internal boundary -> just move into new layer
                    if uz>0 && layeri<nLayers
                        layeri = layeri+1;                         % photon will exit bottom next iteration
                    elseif uz<0 && layeri>1
                        layeri=layeri-1;
                    else, alive=false; 
                    end                                            % photon will exit top next iteration
                end
            else                                                   % photon stays within the current layer for this step
                % Scattering step
                x = x + stepSize*ux; y = y + stepSize*uy; z = z + stepSize*uz;

                % Absorption
                dw = w*(mua/mut);
                w = w - dw; abs_weight_sum = abs_weight_sum + dw;

                % % Absorption maps: Tally z-fluence and x-fluence
                idx_z = floor(z/dz)+1; idx_z = min(max(idx_z,1), nbinsZ);
                fluence_z(idx_z) = fluence_z(idx_z) + dw;
                idx_x = floor((x+xMax)/dx)+1; idx_x = min(max(idx_x,1), nbinsX);

                fluence_xz_temp(idx_x, idx_z) = fluence_xz_temp(idx_x, idx_z) + dw;     

                % Russian roulette
                if w <= rr_threshold
                    if rand <= rr_p, w = w/rr_p;
                    else, alive=false; break; end
                end
                w = max(w, 0);                                     % prevents w from being negative

                % Scatter direction update
                if abs(g0)<1e-12
                    cos_theta = 2*rand - 1;
                else
                    xi = rand;
                    tmp = (1 - g0^2)/(1 - g0 + 2*g0*xi);
                    cos_theta = (1/(2*g0))*(1+g0^2 - tmp);
                    cos_theta = max(-1,min(1,cos_theta));
                end
                sin_theta = sqrt(max(0,1-cos_theta^2));
                phi = 2*pi*rand;

                if abs(uz)>0.99999
                    ux_new = sin_theta*cos(phi);
                    uy_new = sin_theta*sin(phi);
                    uz_new = sign(uz)*cos_theta;
                else
                    denom = sqrt(1-uz^2);
                    ux_new = (sin_theta*(ux*uz*cos(phi)-uy*sin(phi))/denom)+ux*cos_theta;
                    uy_new = (sin_theta*(uy*uz*cos(phi)+ux*sin(phi))/denom)+uy*cos_theta;
                    uz_new = -sin_theta*cos(phi)*denom+uz*cos_theta;
                end
                rnorm = sqrt(ux_new^2+uy_new^2+uz_new^2);
                ux=ux_new/rnorm; uy=uy_new/rnorm; uz=uz_new/rnorm;

            end
        end                                                        % while alive                                                                          

    % Add absorbed fluence ONLY if it hit the detectors
    if pdetected == 1
        fluence_xz_reflect = fluence_xz_reflect + fluence_xz_temp;
    end

        if storeMaxDepth
            maxDepth_all(p) = curr_max_z;
            pathLength_all(p) = curr_path_length;
        end
    end                                                            % Photon loop

    % Save results
    Reflectance(iw)= top_weight_sum / N_photons * 100;
    Absorbance(iw) = abs_weight_sum / N_photons * 100;
    fprintf(['\n Wavelength %d nm:    Reflectance = %.3f%%  Absorbance = %.3f%% '], wl, Reflectance(iw), Absorbance(iw));

    % Fluence maps
    fluence_reflect_xz_density = fluence_xz_reflect'*10 / dz;      % Normalize to per cm of depth
    
    H = fspecial('gaussian', [5 5], 3);                            % to make the signal smoother
    fluence_reflect_xz_density = imfilter(fluence_reflect_xz_density, H, 'replicate');
    
    figure('Name', sprintf('Fluence maps at %d nm', wl));
    imagesc(xBins, zBins, fluence_reflect_xz_density);
    axis xy; xlim([min(xBins) max(xBins)]); ylim([0 total_depth]);
    colormap(hot); c = colorbar;
    c.Label.String = 'Fluence rate (W·cm^{-2}·W_{incident}^{-1})';
    caxis([0 400]);
    c.FontSize = 12;
    xlabel('x (mm)'); ylabel('Depth from surface (mm)','FontSize',12);
    title(sprintf('Reflectance fluence \n %d nm', wl),'FontSize',16);
    set(gca, 'YDir', 'reverse');
    for zb = zBound, yline(zb, 'w--', 'LineWidth', 1); end

    % After simulation for a given wavelength:
    % Max depths
    valid_idx = ~isnan(maxDepth_all);
    depths = maxDepth_all(valid_idx);
    maxDepths{iw} = depths;
    % Optical path length (OPL) 
    valid_idx = ~isnan(pathLength_all);
    OPL = pathLength_all(valid_idx);
    OPL_all{iw} = OPL;
    
    % Summary stats
    meanDepth = mean(depths);
    meanOPL = mean(OPL);
    fprintf('Mean depth = %.3f mm\n',meanDepth);
    fprintf('Mean OPL = %.3f mm',meanOPL);
    %% --- Compute absorption fraction per layer ---
    layerAbs = zeros(1, nLayers);
    for i = 1:nLayers
        zStart = zBound(i);
        zEnd = zBound(i+1);
        idx = zBins >= zStart & zBins < zEnd;
        layerAbs(i) = sum(fluence_z(idx));                         % total absorbed weight in that layer
    end
    layerAbsFraction = layerAbs / sum(layerAbs);                   % Normalize to fraction of total absorption
    
    % Display results 
    fprintf('\nLayer absorption fractions for %d nm:\n', wl);
    for i = 1:nLayers
        fprintf('  %-8s: %.3f (%.1f%%)\n', layerNames{i}, ...
            layerAbsFraction(i), layerAbsFraction(i)*100);
    end
    
    % Bar plot of absorption fraction
    figure;
    bar(layerAbsFraction * 100, 'FaceColor', [0.3 0.6 0.8]);
    set(gca, 'XTick', 1:nLayers, 'XTickLabel', layerNames);
    ylabel('Absorbed energy fraction (%)','FontSize',12);
    ylim([0 70])
    xlabel('Tissue layer');
    title(sprintf('Layer-specific absorption fractions at %d nm', wl),'FontSize',14);
    y = layerAbsFraction * 100;  
    for i = 1:nLayers
        text(i, y(i) + 0.5, sprintf('%.1f%%', y(i)), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 10);
    end
    % --- Store results for combined plots later ---
    fluence_reflect_all{iw} = fluence_xz_reflect;   % store 2D fluence map
    layerAbsFraction_all{iw} = layerAbsFraction;    % store layer absorption fractions

end 
disp('Simulation completed.');
%%
%% --- Combined plots for all wavelengths ---

% 1) Fluence maps comparison (reflectance only)
figure('Name','Fluence maps for all wavelengths','Position',[100 100 1200 800]);
for i = 1:length(lambda)
    subplot(2,2,i);
    wl = lambda(i);
    fluence_reflect_xz_density = imfilter(fluence_reflect_all{i}'*10/dz, fspecial('gaussian',[5 5],3), 'replicate');
    imagesc(xBins, zBins, fluence_reflect_xz_density);
    axis xy; xlim([-20 20]); ylim([0 total_depth]);
    colormap(hot);
    caxis([0 400]); 
    title(sprintf('%d nm', wl),'FontSize',12);
    xlabel('x (mm)'); ylabel('Depth (mm)');
    for zb = zBound, yline(zb,'w--','LineWidth',1); end
    set(gca,'YDir','reverse');
end
c = colorbar;
c.Label.String = 'Fluence rate (W·cm^{-2}·W_{incident}^{-1})';
%exportgraphics(gcf, 'P9_30_80_fluence.png', 'Resolution', 300)
%%
% 2) Layer absorption fractions comparison
figure('Name','Layer absorption fractions for all wavelengths','Position',[100 100 1200 500]);
for i = 1:length(lambda)
    subplot(1,4,i);
    wl = lambda(i);
    bar(layerAbsFraction_all{i}*100, 'FaceColor', [0.3 0.6 0.8]);
    set(gca,'XTick',1:nLayers,'XTickLabel',layerNames);
    ylim([0 100]);
    xlabel('Layer'); ylabel('Absorption (%)');
    title(sprintf('%d nm', wl),'FontSize',12);
    for j = 1:nLayers
        val = layerAbsFraction_all{i}(j) * 100;
        text(j, val + 0.5, sprintf('%.1f%%', val), ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
    end
end
exportgraphics(gcf, 'P9_30_80_AEF.png', 'Resolution', 300)
%% --- Compare optical path length vs. penetration depth between wavelengths ---
figure;

% Plot histogram of max penetration depth
subplot(1,2,1);
hold on;
for i = 1:length(lambda)
    validDepth = ~isnan(maxDepths{i});
    histogram(maxDepths{i}(validDepth), 80, ...
        'Normalization', 'count', ...
        'DisplayStyle', 'stairs', ...
        'LineWidth', 2, ...
        'DisplayName', sprintf('%d nm', lambda(i)));
end

% Draw vertical lines for each layer boundary
for k = 1:length(zBound)
    xline(zBound(k), '--k', 'LineWidth', 1);
    if k <= length(layerNames)
        text(zBound(k) + 0.1, 5e3, layerNames{k}, ...
            'FontSize', 10, 'FontWeight', 'bold', ...
            'Rotation', 90, 'VerticalAlignment', 'bottom');
    end
end
set(gca, 'YScale', 'log');
xlim([0 total_depth])
xlabel('Maximum penetration depth (mm)');
ylabel('Photon counts');
title('Penetration depth distribution');
legend('970 nm');
grid on;

% Plot histogram of total optical path length
subplot(1,2,2);
hold on;
for i = 1:length(lambda)
    validOPL = ~isnan(OPL_all{i});
    histogram(OPL_all{i}(validOPL), 80, ...
        'Normalization', 'count', ...
        'DisplayStyle', 'stairs', ...
        'LineWidth', 2, ...
        'DisplayName', sprintf('%d nm', lambda(i)));
end
set(gca, 'YScale', 'log');
xlabel('Optical path length (mm)');
ylabel('Photon counts');
title('Optical path length distribution');
legend('show');
grid on;

sgtitle('Photon transport behaviour');