% SPECIESMANAGERCOMPONENT Manages multicomponent gas mixture properties and chemical reaction rates for the SMR and WGS reactions.
classdef SpeciesManagerComponent < IComponent
    properties
        noi (1,1) double = 0                    % Number of outer iterations [-]

        % Dependencies
        grid Grid2D {mustBeScalarOrEmpty}
        flow FlowComponent {mustBeScalarOrEmpty}
        species dictionary                      % Dictionary of chemical species
        reactions dictionary                    % Dictionary of chemical reactions

        Y_total (:,:) double                    % Sum of mass fractions of all species [-]
        M_mix (:,:) double                      % Molar mass of the mixture [g/mol]

        D_f (1,1) function_handle = @(x) 0      % Function used to calculate the effective mass diffusivity in the mixture for all species

        R double = 8.314472                     % Universal gas constant [J/(mol*K)]

        Jx_sum (:,:) double                     % Sum of diffusive fluxes in the x direction for all species [kg/s]  
        Jr_sum (:,:) double                     % Sum of diffusive fluxes in the r direction for all species [kg/s]
        urf_J_sum (1,1) double = 0.0001         % Underrelaxation factor used to update the sum of diffusive fluxes

        % Solver settings
        inner_iters (1,1)                       % Number of inner iterations per outer iteration
        residual_history_species containers.Map % Residual history of chemical species
        residual_history_reactions containers.Map % Residual history of chemical reactions
    end
    methods
        % Constructor
        function obj = SpeciesManagerComponent(grid, flow, D_function, inner_iters)
            arguments
                grid (1,1) Grid2D
                flow (1,1) FlowComponent
                D_function (1,1) function_handle        % Function used to calculate species diffusivity in the mixture
                inner_iters (1,1) double                % Number of inner iterations per outer iteration
            end

            % Assigning the properties
            obj.noi = 0;

            obj.grid = grid;
            obj.flow = flow;
            obj.reactions = configureDictionary("string", "cell");

            obj.Y_total = ones(grid.sz);
            obj.M_mix = ones(grid.sz);
            
            obj.D_f = D_function;
            
            obj.Jx_sum = zeros(grid.sz + [1 0]);
            obj.Jr_sum = zeros(grid.sz + [0 1]);
            
            obj.inner_iters = inner_iters;
            obj.residual_history_species = containers.Map();
            obj.residual_history_reactions = containers.Map();
        end

        % Adds a species to the set of governed species
        function add_species(obj, species)
            arguments
                obj (1,1) SpeciesManagerComponent
                species (1,1) SpeciesComponent
            end
            obj.species(species.name) = species;
            obj.residual_history_species(species.name) = zeros([max([obj.noi 10000]) 1]);
        end

        function add_reaction(obj, reaction)
            arguments
                obj (1,1) SpeciesManagerComponent
                reaction (1,1) ChemicalReactionSubcomponent
            end
            obj.reactions(reaction.name) = {reaction};
            obj.residual_history_reactions(reaction.name) = zeros([max([obj.noi 10000]) 1]);
        end

        % Updates the physical properties and reaction rates, recalculates 
        % the sum of mass fractions for all species, molar mass of the 
        % mixture and the sum of diffusive fluxes of all species
        function update_properties(obj)
            species_components = values(obj.species);
            n_species = numel(species_components);

            % Sum of mass fractions [-]
            Y_total_new = zeros(obj.grid.sz);
            % Molar mass of the mixture [g/mol]
            % M_mix = 1 / sum(Yi/Mi); 
            % Yi - mass fraction of species i, Mi - molar mass of species i
            M_mix_new = zeros(obj.grid.sz);
            % Sum of diffusive fluxes of all species [kg/s]
            Jx_sum_new = zeros(obj.grid.sz + [1 0]);
            Jr_sum_new = zeros(obj.grid.sz + [0 1]);

            for i = 1:n_species
                % Clipping the negative mass fractions - negative values
                % cause complex numbers to appear when updating the SMR
                % reaction rate and calculating physical properties
                species_components(i).Y = clip(species_components(i).Y, 0, Inf);

                Y_total_new = Y_total_new + species_components(i).Y;
            end

            % Calculating the molar mass of the mixture and the sum of
            % diffusive fluxes
            for i = 1:n_species
                M_mix_new = M_mix_new + species_components(i).Y ./ (species_components(i).M  * Y_total_new);
                Jx_sum_new = Jx_sum_new + species_components(i).Jx;
                Jr_sum_new = Jr_sum_new + species_components(i).Jr;
            end
            M_mix_new = 1 ./ M_mix_new;

            % Calculating partial pressures for all species
            for i = 1:n_species
                species_components(i).p_partial = (species_components(i).Y ./ Y_total_new) .* M_mix_new / species_components(i).M .* obj.flow.p; % [Pa]
            end

            % Assigning the calculated sum of mass fractions and the molar
            % mass of the mixture
            obj.Y_total = Y_total_new;
            obj.M_mix = M_mix_new;

            % Updating the sum of diffusive fluxes of all species used by 
            % the mass correction term for Fick's law based diffusion
            obj.Jx_sum = obj.Jx_sum + obj.urf_J_sum * (Jx_sum_new - obj.Jx_sum);
            obj.Jr_sum = obj.Jr_sum + obj.urf_J_sum * (Jr_sum_new - obj.Jr_sum);

            obj.update_species_diffusivity();
            obj.update_reaction_rates();
            obj.update_source_terms();
        end

        % Updates the effective mass diffusivity in the mixture for all species
        function update_species_diffusivity(obj)
            species_names = keys(obj.species);
            num_species = numel(species_names);

            D_species = obj.D_f();
            for i = 1:num_species
                name = species_names(i);
                obj.species(name).D = D_species(name); % [m^2/s]
            end
        end


        % Updates the reaction rates of modeled reactions
        function update_reaction_rates(obj)
            reaction_components = values(obj.reactions);
            for i = 1:numel(reaction_components)
                reaction_components{i}.update_reaction_rate();
            end
        end

        % Updates source terms for all species
        function update_source_terms(obj)
            % The constant source term [kg/(m^3*s)]:
            % src_i = M_i * sum_r (v_r,i * R_r)
            % M_i - molar mass of species i [kg/mol] - values have to be
            % multiplied by 1/1000 as molar mass is in g/mol
            % v_r,i - stoichiometric coefficient of species i in the reaction r [-]; R_r - reaction rate of the reaction r [mol/(m^3*s)]
            g_TO_kg = 1 / 1000;

            species_components = values(obj.species);
            reaction_components = values(obj.reactions);

            % Resetting the species source terms
            for i = 1:numel(species_components)
                sp = species_components(i);
                sp.src = zeros(obj.grid.sz);
            end

            % Accumulate contributions from all reaction
            for i = 1:numel(reaction_components)
                r = reaction_components{i};
                R_r = r.R;
                stoich = r.stoichiometric_coefficients;
                stoich_keys = keys(stoich);
                stoich_vals = values(stoich);

                for j = 1:numel(stoich_keys)
                    sp = obj.species(stoich_keys(j));
                    sp.src = sp.src + stoich_vals(j) * R_r;
                end
            end

            % Multiplying the source terms by the molar mass
            for i = 1:numel(species_components)
                sp = species_components(i);
                sp.src = sp.src * sp.M * g_TO_kg;
            end
        end

        % Performs a single iteration and returns whether every species 
        % component has converged
        function converged = iterate(obj)
            converged = true;
            obj.noi = obj.noi + 1;

            species_components = values(obj.species);
            species_names = keys(obj.species);

            % Updating properties
            obj.update_properties();

            for i = 1:obj.inner_iters
                % Updating properties and performing an inner iteration for every species
                for j = 1:numel(species_components)
                    species_components(j).inner_iteration();
                end
                
                obj.update_properties();
            end

            % Calculating the residual and checking convergence
            for j = 1:numel(species_components)
                res = species_components(j).calculate_scaled_residual();
                res_hist = obj.residual_history_species(species_names(j));
                res_hist(obj.noi) = res;
                obj.residual_history_species(species_names(j)) = res_hist;
                converged = converged && res < species_components(j).tol;
            end

            reaction_components = values(obj.reactions);
            for j = 1:numel(reaction_components)
                reaction_component = reaction_components{j};
                res = reaction_component.calculate_residual();
                res_hist = obj.residual_history_reactions(reaction_component.name);
                res_hist(obj.noi) = res;
                obj.residual_history_reactions(reaction_component.name) = res_hist;
                converged = converged && res < reaction_component.tol;
            end
        end
    end
end