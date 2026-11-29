% CHEMICALREACTIONSUBCOMPONENT Models a single chemical reaction.
classdef (Abstract) ChemicalReactionSubcomponent < handle
    properties (Abstract)
        name (1,1) string                       % Reaction name
        stoichiometric_coefficients dictionary  % Stoichiometric coefficients of reactants and products

        delta_Hr double         % Reaction enthalpy [J/mol] - polynomial of temperature [K]
        delta_G0r double        % Reaction change of standard Gibbs free energy [J/mol] - polynomial of temperature [K]
    end

    properties
        % Dependencies
        species_manager SpeciesManagerComponent {mustBeScalarOrEmpty}

        % Reaction properties
        R (:,:) double          % Volumetric reaction rate [mol/(m^3*s)]
        R_ideal (:,:) double    % Volumetric reaction rate calculated using the reaction rate function [mol/(m^3*s)]

        % Component settings
        tol (1,1) double {mustBeNonnegative}    % Convergence criteria [-]
        relaxation_factor (1,1) double          % Relaxation factor [-]
    end

    methods
        % Constructor
        function obj = ChemicalReactionSubcomponent(species_manager, tol, relaxation_factor)
            arguments
                species_manager (1,1) SpeciesManagerComponent
                tol (1,1)
                relaxation_factor (1,1)
            end

            % Assigning the properties
            obj.species_manager = species_manager;

            obj.R = zeros(species_manager.grid.sz);
            obj.R_ideal = zeros(species_manager.grid.sz);

            obj.tol = tol;
            obj.relaxation_factor = relaxation_factor;

            species_manager.add_reaction(obj);
            obj.initialize();
        end

        % Checks whether every required species is connected to the species manager and computes the reaction enthalpy and the reaction standard gibbs free energy change polynomials 
        function initialize(obj)
            if any(cellfun(@(k) ~isKey(obj.species_manager.species, k), keys(obj.stoichiometric_coefficients)))
                error("Reaction requires species not present in the species manager");
            end

            % Calculating the reaction enthalpy and standard Gibbs free energy change, TBD
        end

        % Calculates the ideal reaction rate (using current values) and updates the reaction rate
        function update_reaction_rate(obj)
            obj.R_ideal = obj.calculate_reaction_rate();
            obj.R = obj.R + obj.relaxation_factor * (obj.R_ideal - obj.R);
        end
        
        % Calculates the residual measuring whether the reaction rate changes across the iterations
        function res = calculate_residual(obj)
            eps = 1e-8;
            res = sum(abs(obj.R - obj.R_ideal), 'all') / ...
                  max(sum(abs(obj.R_ideal), "all"), eps);
        end
    end

    methods (Abstract)
        % Calculates the reaction rate using current properties
        reaction_rate =  calculate_reaction_rate(obj);
    end
end