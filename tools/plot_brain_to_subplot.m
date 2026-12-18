function brain_fig_handle = plot_brain_to_subplot(target_axes, surface_file, node_file, config_file, plot_title)
% PLOT_BRAIN_TO_SUBPLOT - Plot BrainNetViewer brain visualization in subplot using copyobj
%
% This function generates a brain visualization using BrainNetViewer and copies
% the graphics objects to a target subplot axes, allowing integration of 
% BrainNetViewer plots into existing figure layouts.
%
% SYNTAX:
%   brain_fig_handle = plot_brain_to_subplot(target_axes, surface_file, node_file, config_file, plot_title)
%
% INPUTS:
%   target_axes   - Handle to the target axes where the brain plot should appear
%   surface_file  - Path to BrainNetViewer surface file (.nv)
%   node_file     - Path to BrainNetViewer node file (.node)
%   config_file   - Path to BrainNetViewer configuration file (.mat)
%   plot_title    - String for the subplot title
%
% OUTPUT:
%   brain_fig_handle - Handle to the temporary BrainNetViewer figure (for cleanup)
%
% EXAMPLE:
%   % Create a figure with subplots
%   figure('Position', [100, 100, 1200, 600]);
%   tiledlayout(1,2,'TileSpacing','Compact','Padding','Compact')
%   
%   % First subplot
%   ax1 = nexttile;
%   brain_fig1 = plot_brain_to_subplot(ax1, 'surface.nv', 'nodes.node', 'config.mat', 'Brain Plot 1');
%   
%   % Second subplot  
%   ax2 = nexttile;
%   brain_fig2 = plot_brain_to_subplot(ax2, 'surface.nv', 'nodes.node', 'config.mat', 'Brain Plot 2');
%   
%   % Clean up temporary figures
%   if ishandle(brain_fig1), close(brain_fig1); end
%   if ishandle(brain_fig2), close(brain_fig2); end
%
% AUTHOR: Created for ATiN EEG-fMRI Modeling project
% DATE: September 2025

    % Clear any existing graphics in target axes first
    cla(target_axes);
    
    % Generate BrainNetViewer plot in separate figure
    brain_fig_handle = BrainNet_MapCfg(surface_file, node_file, config_file);
    
    % Wait a moment for the figure to be fully created
    pause(0.5);
    
    % Get the brain figure and its axes
    if ishandle(brain_fig_handle)
        brain_axes = findobj(brain_fig_handle, 'Type', 'axes');
        
        if ~isempty(brain_axes)
            % Use the first (and usually only) axes
            source_axes = brain_axes(1);
            
            % Copy all children from brain axes to target axes
            brain_children = get(source_axes, 'Children');
            if ~isempty(brain_children)
                copyobj(brain_children, target_axes);
                
                % Copy important axes properties
                set(target_axes, 'XLim', get(source_axes, 'XLim'));
                set(target_axes, 'YLim', get(source_axes, 'YLim'));
                set(target_axes, 'ZLim', get(source_axes, 'ZLim'));
                set(target_axes, 'View', get(source_axes, 'View'));
                set(target_axes, 'DataAspectRatio', get(source_axes, 'DataAspectRatio'));
                
                % Copy axis direction properties to prevent flipping
                try
                    set(target_axes, 'XDir', get(source_axes, 'XDir'));
                    set(target_axes, 'YDir', get(source_axes, 'YDir'));
                    set(target_axes, 'ZDir', get(source_axes, 'ZDir'));
                catch
                    % If direction properties fail, continue
                end
                
                % Copy camera properties to preserve orientation
                try
                    set(target_axes, 'CameraPosition', get(source_axes, 'CameraPosition'));
                    set(target_axes, 'CameraTarget', get(source_axes, 'CameraTarget'));
                    set(target_axes, 'CameraUpVector', get(source_axes, 'CameraUpVector'));
                    set(target_axes, 'CameraViewAngle', get(source_axes, 'CameraViewAngle'));
                catch
                    % If camera properties fail, continue
                end
                
                % Set visual properties
                axis(target_axes, 'off');
                daspect(target_axes, [1 1 1]);
                
                % Add title if provided
                if nargin > 4 && ~isempty(plot_title)
                    title(target_axes, plot_title, 'FontSize', 12, 'FontWeight', 'bold');
                end
                
                % Set white background for subplot
                set(target_axes, 'Color', 'w');
                
                % Safely set figure background to white
                try
                    fig_handle = ancestor(target_axes, 'figure');
                    if ~isempty(fig_handle)
                        set(fig_handle, 'Color', 'w');
                    end
                catch
                    % If setting figure background fails, just continue
                end
                
                % Copy lighting from BrainNetViewer as-is (no modifications)
                lights = findobj(source_axes, 'Type', 'light');
                if ~isempty(lights)
                    for i = 1:length(lights)
                        light_pos = get(lights(i), 'Position');
                        light_style = get(lights(i), 'Style');
                        light_color = get(lights(i), 'Color');
                        light('Parent', target_axes, 'Position', light_pos, ...
                              'Style', light_style, 'Color', light_color);
                    end
                end
                
                % Copy material and lighting properties from source axes
                try
                    % Copy lighting mode
                    source_lighting = get(source_axes, 'Lighting');
                    set(target_axes, 'Lighting', source_lighting);
                catch
                end
                
                % Copy shading properties from patch objects
                try
                    source_patches = findobj(source_axes, 'Type', 'patch');
                    target_patches = findobj(target_axes, 'Type', 'patch');
                    
                    if ~isempty(source_patches) && ~isempty(target_patches)
                        % Copy face lighting properties
                        face_lighting = get(source_patches(1), 'FaceLighting');
                        set(target_patches, 'FaceLighting', face_lighting);
                        
                        % Copy edge lighting properties  
                        edge_lighting = get(source_patches(1), 'EdgeLighting');
                        set(target_patches, 'EdgeLighting', edge_lighting);
                        
                        % Copy alpha properties
                        face_alpha = get(source_patches(1), 'FaceAlpha');
                        set(target_patches, 'FaceAlpha', face_alpha);
                        
                        % Copy material properties that affect brightness
                        material_props = {'AmbientStrength', 'DiffuseStrength', 'SpecularStrength', ...
                                        'SpecularExponent', 'SpecularColorReflectance'};
                        for j = 1:length(material_props)
                            try
                                prop_val = get(source_patches(1), material_props{j});
                                set(target_patches, material_props{j}, prop_val);
                            catch
                                % Property might not exist, continue
                            end
                        end
                        
                        % Fix mesh darkness issues
                        % Increase ambient strength slightly to combat darkness
                        try
                            current_ambient = get(target_patches(1), 'AmbientStrength');
                            set(target_patches, 'AmbientStrength', min(1.0, current_ambient * 1.1));
                        catch
                        end
                        
                        % Ensure proper face color mode
                        try
                            face_color = get(source_patches(1), 'FaceColor');
                            set(target_patches, 'FaceColor', face_color);
                        catch
                        end
                    end
                catch
                    % If patch property copying fails, continue
                end
                
                % Force refresh of target axes
                drawnow;
            else
                warning('No graphics objects found in BrainNetViewer axes');
            end
            
        else
            warning('No axes found in BrainNetViewer figure');
        end
    else
        warning('Failed to create BrainNetViewer figure');
        brain_fig_handle = [];
    end
end
