% ENTROPY_GENERATION_CHEMICAL_REACTION Calculates volumetric entropy generation from chemical reactions.
%
% Inputs:
%   grid (1,1) Grid2D - Computational grid
%   energy_component (1,1) EnergyComponent - Used for temperature field [K]
%   flow_component (1,1) FlowComponent - Used for pressure field [Pa]
%   species_manager (1,1) SpeciesManagerComponent - Species properties and reaction rates
%
% Outputs:
%   entropy_generation (:,:) double - Local entropy generation rate [W/(m^3*K)]
function entropy_generation = entropy_generation_chemical_reaction(grid, energy_component, flow_component, species_manager)
    arguments
        grid (1,1) Grid2D
        energy_component (1,1) EnergyComponent
        flow_component (1,1) FlowComponent
        species_manager (1,1) SpeciesManagerComponent
    end
    % Entropy generation due to a chemical reaction is calculated using the
    % following formula
    % s_gen = -(delta_G_r * r) / T; [W/(m^3*K)]
    % Where: T - temperature [K], r - reaction rate [mol/(m^3*s]
    % delta_G_r - Gibbs free energy change of a reaction [J/mol] which can
    % be calculated as following
    % delta_G_r = delta_G_r_0 + R * T * ln(Q)
    % delta_G_r_0 - standard Gibbs free energy change of a reaction [J/mol]
    % Q - reaction quotient [-]; R - universal gas constant = 8.314 [J/(mol*K)]

    % Reference pressure - 1 bar = 10^5 Pa
    p_ref = 1e5; % [Pa]

    % A small number used to avoid division by zero
    eps = 1e-12;

    entropy_generation = zeros(grid.sz);

    % Calculating the entropy generation for every reaction
    reaction_components = values(species_manager.reactions);
    for i = 1:numel(reaction_components)
        reaction = reaction_components{i};
        delta_G0 = polyval(reaction.delta_G0r, energy_component.temp); % [J/mol]
        
        % Calculating the logarithm of the reaction quotient
        % ln(Q_r) = sum(nu_i,r * ln(p_i / p_ref))
        % Q_r - reaction quotient of reaction r
        % nu_i,r - stoichiometric coefficient of species i in reaction r
        % p_i - partial pressure of species i [Pa], p_ref - reference pressure [Pa]
        log_Q = zeros(grid.sz);
        stoich = reaction.stoichiometric_coefficients;
        stoich_keys = keys(stoich);
        for j = 1:numel(stoich_keys)
            sp_key = stoich_keys(j);
            p_i = clip(species_manager.species(sp_key).p_partial, eps, inf); % Partial pressure of species [Pa], clipped to avoid log(0) problems
            log_Q = log_Q + stoich(sp_key) * (log(p_i) - log(p_ref));
        end

        delta_G = delta_G0 + species_manager.R .* energy_component.temp .* log_Q; % [J/mol]
        
        reaction_entropy_generation = -delta_G .* reaction.R ./ energy_component.temp; % [W/(m^3*K)]
        entropy_generation = entropy_generation + reaction_entropy_generation; % [W/(m^3*K)]
    end
end