% WGSEQUILIBRIUM Models the water-gas-shift reaction under the assumption that it is in the state of equilibrium
classdef WGSEquilibrium < ChemicalReactionSubcomponent
    properties
        name = "WGS"
        stoichiometric_coefficients = dictionary("CO", -1, "H2O", -1, "CO2", 1, "H2", 1)

        % Reaction enthalpy [J/mol] - polynomial of temperature [K]
        delta_Hr = [2.563977875923532e-09, -1.163445257819235e-05, 0.017949454968009, -1.182340818199378, -4.247549893130190e+04]
        % Reaction change of standard Gibbs free energy [J/mol] - polynomial of temperature [K]
        delta_G0r = [-9.567496942495305e-10, 6.090518653514345e-06, -0.017527727943031, 52.367574548268806, -4.299681949526121e+04]

        % Dependencies
        grid Grid2D {mustBeScalarOrEmpty}
        energy EnergyComponent {mustBeScalarOrEmpty}
    end

    methods
        % Constructor
        function obj = WGSEquilibrium(species_manager, grid, energy, tol, relaxation_factor)
            arguments
                species_manager (1,1) SpeciesManagerComponent
                grid (1,1) Grid2D
                energy (1,1) EnergyComponent
                tol (1,1) double {mustBeNonnegative} % Convergence criteria [-]
                relaxation_factor (1,1) % Relaxation factor [-]
            end
            % Call to the parent class constructor
            obj = obj@ChemicalReactionSubcomponent(species_manager, tol, relaxation_factor);

            obj.grid = grid;
            obj.energy = energy;
        end

        % Calculates the reaction rate using current properties
        function reaction_rate = calculate_reaction_rate(obj)
            % Rate is calculated assuming that the reaction is always in equilibrium
            h2o_component = obj.species_manager.species("H2O");
            h2_component = obj.species_manager.species("H2");
            co_component = obj.species_manager.species("CO");
            co2_component = obj.species_manager.species("CO2");

            % Correction to the mass fraction: Y = Y* + b * v * R; b = volume * M / aP
            % Y - mass fraction [-], v - stoichiometric coefficient [-]
            % R - reaction rate [mol/(m^3*s)]
            % b [m^3*s/mol], volume [m^3], M - molar mass [kg/mol]
            % aP - central coefficient of the discretized transport equation of the species [kg/s]
            % Molar mass has to be divided by 1000 as its units are g/mol
            g_TO_kg = 1 / 1000;
            b_h2o = obj.grid.volume * (h2o_component.M * g_TO_kg) ./ h2o_component.aP;
            b_h2 = obj.grid.volume * (h2_component.M * g_TO_kg) ./ h2_component.aP;
            b_co = obj.grid.volume * (co_component.M * g_TO_kg) ./ co_component.aP;
            b_co2 = obj.grid.volume * (co2_component.M * g_TO_kg) ./ co2_component.aP;

            % The water-gas-shift reaction rate is calculated using a rate
            % correction approach, the rate is relaxed to prevent oscillations

            % The equation for equilibrium constant is formulated using
            % mass fractions which are substituted by the correction formula
            % A quadratic equation is then obtained

            % The equilibrium constant [-] - it is multiplied by the molar
            % masses of species taking part in the reaction
            delta_G0 = polyval(obj.delta_G0r, obj.energy.temp);
            K_sh = exp(-delta_G0 ./ (obj.species_manager.R * obj.energy.temp)); 
            K_sh_m = K_sh * ((co2_component.M * h2_component.M) / (co_component.M * h2o_component.M)); % [-]

            % The coefficients of the quadratic equation
            A = K_sh_m .* b_co .* b_h2o - b_co2 .* b_h2; % [m^6*s^2/mol^2]
            B = -K_sh_m .* (b_co .* h2o_component.Y + b_h2o .* co_component.Y) - (b_co2 .* h2_component.Y + b_h2 .* co2_component.Y); % [m^3*s/mol]
            C = K_sh_m .* co_component.Y .*  h2o_component.Y - co2_component.Y .* h2_component.Y; % [-]

            B_2A = -B ./ (2 * A); % [mol/(m^3*s)]
            delta_2A = B .* B - 4 * A .* C;
            pos_delta = delta_2A >= 0; % Logical mask whether delta is non-negative
            delta_2A = sqrt(delta_2A .* pos_delta) ./ (2 * A); % [mol/(m^3*s)]

            reaction_rate_corr = (B_2A - delta_2A) .* pos_delta; % [mol/(m^3*s)]
            reaction_rate = obj.R + reaction_rate_corr;

            % At least one species is missing - the reaction rate should relax to zero
            mask = co_component.Y == 0 | h2o_component.Y == 0 | co2_component.Y == 0 | h2_component.Y == 0;
            reaction_rate(mask) = 0;
        end
    end
end