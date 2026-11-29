% SMRMOZDZIERZ Models the steam methane reforming reaction using the reaction rate developed by Mozdzierz et. al.
classdef SMRMozdzierz < ChemicalReactionSubcomponent
    properties
        name = "SMR"
        stoichiometric_coefficients = dictionary("CH4", -1, "H2O", -1, "CO", 1, "H2", 3)

        % Reaction enthalpy [J/mol] - polynomial of temperature [K]
        delta_Hr = [-1.515651567024407e-09, 1.538155721897593e-05, -0.055034658100429, 80.715671242009880, 1.861716447722712e+05]
        % Reaction change of standard Gibbs free energy [J/mol] - polynomial of temperature [K]
        delta_G0r = [-5.726839566673235e-09, 3.112077001090684e-05, -0.064421568253950, -1.945144894332013e+02, 2.063669814811843e+05]

        % Dependencies
        flow FlowComponent {mustBeScalarOrEmpty}
        energy EnergyComponent {mustBeScalarOrEmpty}

        a double = 0.89         % Order of the SMR reaction with respect to methane [-]
        b double = 0.05         % Order of the SMR reaction with respect to water [-]
        A_st double = 1.354e-3  % Arrhenius constant of the methane steam reforming reaction [mol/(g*s*Pa^(a+b))]
        E_a double = 122500     % Activation energy of the methane steam reforming reaction [J/mol]

        w_cat (:,:) double      % Catalyst density [g/m^3]
    end

    methods
        % Constructor
        function obj = SMRMozdzierz(species_manager, flow, energy, w_cat, tol, relaxation_factor)
            arguments
                species_manager (1,1) SpeciesManagerComponent
                flow (1,1) FlowComponent
                energy (1,1) EnergyComponent
                w_cat (:,:) double
                tol (1,1) double {mustBeNonnegative} % Convergence criteria [-]
                relaxation_factor (1,1) % Relaxation factor [-]
            end
            % Call to the parent class constructor
            obj = obj@ChemicalReactionSubcomponent(species_manager, tol, relaxation_factor);

            obj.flow = flow;
            obj.energy = energy;
            obj.w_cat = w_cat;
        end

        % Calculates the reaction rate using current properties
        function reaction_rate = calculate_reaction_rate(obj)           
            ch4_component = obj.species_manager.species("CH4");
            h2o_component = obj.species_manager.species("H2O");

            % The steam methane reforming reaction rate is calculated explicitly
            % R_st = w_cat * A_st * exp(-E_a/(R*T)) * p_ch4^a * p_h2o^b [mol/(m^3*s)]
            % = w_cat * A_st * exp(-E_a/(R*T)) * p^(a+b) * X_ch4^a * X_h2o^b
            % = w_cat * A_st * exp(-E_a/(R*T)) * (p*M_mix)^(a+b) * Y_ch4^a * Y_h2o^b / (M_ch4^a*M_h2o^b)
            % w_cat - catalyst density [g/m^3], A_st - Arrhenius constant of the methane steam reforming reaction [mol/(g*s*Pa^(a+b))
            % E_a - activation energy of the methane steam reforming reaction [J/mol], R - universal gas constant [J/(mol*K)], T - temperature [K]
            % p_i - partial pressure of species i [Pa], p - pressure [Pa], X_i - molar fraction of species i [-], Y_i - mass fraction of species i [-]
            % M_mix - molar mass of the mixture [kg/mol], M_i - molar mass of species i [kg/mol] 
            G = obj.w_cat * obj.A_st .* exp(-obj.E_a ./ (obj.species_manager.R .* obj.energy.temp)) .* (obj.flow.p .* obj.species_manager.M_mix) .^ (obj.a + obj.b) / (ch4_component.M ^ obj.a * h2o_component.M ^ obj.b); % [mol/(m^3*s)]
            
            reaction_rate = G .* ch4_component.Y .^ obj.a .* h2o_component.Y .^ obj.b ./ obj.species_manager.Y_total .^ (obj.a + obj.b);
        end
    end
end 