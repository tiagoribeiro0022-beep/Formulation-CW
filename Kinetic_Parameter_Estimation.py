import numpy  # Imports mathematical functions and numerical array operations.

import pandas  # Imports functions for reading and processing experimental data.

import scipy.optimize  # Imports optimisation functions for kinetic parameter estimation.

import matplotlib.pyplot  # Imports functions for plotting graphs.

experimental_data = pandas.read_csv("SoF-Coursework-26-27-KineticData.csv")  # Reads the experimental kinetic data from the CSV file.

print(experimental_data)  # Displays the imported experimental data in the terminal.

# EXTRACT EXPERIMENTAL DATA

supersaturation = experimental_data.iloc[:, 0].to_numpy()  # Extracts all supersaturation values from the first column.

experimental_growth_rate = experimental_data.iloc[:, 1].to_numpy()  # Extracts all experimental growth rates from the second column.

experimental_nucleation_rate = experimental_data.iloc[:, 2].to_numpy()  # Extracts all experimental nucleation rates from the third column.

# PLOT EXPERIMENTAL GROWTH RATE

matplotlib.pyplot.figure()  # Creates a new empty figure.

matplotlib.pyplot.scatter(supersaturation, experimental_growth_rate)  # Plots supersaturation on the x-axis and experimental growth rate on the y-axis.

matplotlib.pyplot.xlabel("Supersaturation [-]")  # Labels the horizontal axis.

matplotlib.pyplot.ylabel("Growth rate [µm/s]")  # Labels the vertical axis and specifies its units.

matplotlib.pyplot.title("Experimental Crystal Growth Rate")  # Gives the graph a descriptive title.

matplotlib.pyplot.grid(True)  # Adds gridlines to make the graph easier to read.

# PLOT EXPERIMENTAL NUCLEATION RATE

matplotlib.pyplot.figure()  # Creates a second empty figure.

matplotlib.pyplot.scatter(supersaturation, experimental_nucleation_rate)  # Plots supersaturation on the x-axis and experimental nucleation rate on the y-axis.

matplotlib.pyplot.xlabel("Supersaturation [-]")  # Labels the horizontal axis.

matplotlib.pyplot.ylabel("Nucleation rate [1/(s kg)]")  # Labels the vertical axis and specifies its units.

matplotlib.pyplot.title("Experimental Primary Nucleation Rate")  # Gives the graph a descriptive title.

matplotlib.pyplot.grid(True)  # Adds gridlines to make the graph easier to read.

# DEFINE THE GROWTH RATE MODEL

def growth_rate_model(supersaturation, growth_rate_constant, growth_rate_exponent):  # Defines the mathematical growth rate equation.

    growth_rate = growth_rate_constant * (supersaturation - 1) ** growth_rate_exponent  # Calculates the growth rate using Equation 1 of the coursework.

    return growth_rate  # Returns the calculated growth rate from the function.

# ESTIMATE GROWTH RATE PARAMETERS

initial_growth_parameter_guesses = [30, 2]  # Sets the initial guesses for the growth rate constant and exponent, respectively.

growth_parameters, growth_parameter_covariance = scipy.optimize.curve_fit(growth_rate_model, supersaturation, experimental_growth_rate, p0=initial_growth_parameter_guesses, bounds=(0, numpy.inf))  # Finds the non-negative kinetic parameters that minimise the sum of squared errors.

growth_rate_constant = growth_parameters[0]  # Extracts the estimated value of the growth rate constant.

growth_rate_exponent = growth_parameters[1]  # Extracts the estimated value of the growth rate exponent.

print("Growth rate constant =", growth_rate_constant)  # Displays the estimated growth rate constant in the terminal.

print("Growth rate exponent =", growth_rate_exponent)  # Displays the estimated growth rate exponent in the terminal.

# PLOT THE FITTED GROWTH RATE

supersaturation_range = numpy.linspace(1, 3, 1000)  # Generates 1000 evenly spaced supersaturation values between one and three.

predicted_growth_rate = growth_rate_model(supersaturation_range, growth_rate_constant, growth_rate_exponent)  # Calculates the predicted growth rates using the estimated kinetic parameters.

matplotlib.pyplot.figure()  # Creates a new figure for comparing the experimental and fitted growth rates.

matplotlib.pyplot.scatter(supersaturation, experimental_growth_rate, label="Experimental data")  # Plots the original experimental measurements as individual points.

matplotlib.pyplot.plot(supersaturation_range, predicted_growth_rate, label="Fitted model", color="red")  # Plots the predicted growth rate as a continuous red line.

matplotlib.pyplot.xlabel("Supersaturation [-]")  # Labels the horizontal axis.

matplotlib.pyplot.ylabel("Growth rate [µm/s]")  # Labels the vertical axis.

matplotlib.pyplot.title("Growth Rate Parameter Estimation")  # Adds a title to the graph.

matplotlib.pyplot.legend()  # Displays a legend distinguishing the experimental data from the fitted model.

matplotlib.pyplot.grid(True)  # Adds gridlines to the graph.

# FILTER EXPERIMENTAL NUCLEATION DATA

valid_nucleation_data = (supersaturation > 1) & (experimental_nucleation_rate > 0)  # Identifies measurements where supersaturation exceeds one and nucleation rate exceeds zero.

filtered_supersaturation = supersaturation[valid_nucleation_data]  # Extracts only the supersaturation values satisfying both conditions.

filtered_nucleation_rate = experimental_nucleation_rate[valid_nucleation_data]  # Extracts the corresponding positive nucleation rates.

# LINEARISE THE NUCLEATION EQUATION

linearised_supersaturation = 1 / (numpy.log(filtered_supersaturation) ** 2)  # Calculates the independent variable of the linearised nucleation equation.

linearised_nucleation_rate = numpy.log(filtered_nucleation_rate)  # Calculates the natural logarithm of each positive experimental nucleation rate.

# ESTIMATE NUCLEATION RATE PARAMETERS

nucleation_gradient, nucleation_intercept = numpy.polyfit(linearised_supersaturation, linearised_nucleation_rate, 1)  # Fits a first-degree polynomial to the transformed data and returns its gradient and intercept.

nucleation_barrier_parameter = -nucleation_gradient  # Calculates parameter B from the negative gradient of the fitted line.

nucleation_rate_constant = numpy.exp(nucleation_intercept)  # Calculates parameter A by taking the exponential of the fitted intercept.

print("Nucleation rate constant =", nucleation_rate_constant)  # Displays the estimated value of parameter A in the terminal.

print("Nucleation barrier parameter =", nucleation_barrier_parameter)  # Displays the estimated value of parameter B in the terminal.

# DEFINE THE NUCLEATION RATE MODEL

def nucleation_rate_model(supersaturation, nucleation_rate_constant, nucleation_barrier_parameter):  # Defines a function representing the primary nucleation rate equation.

    supersaturation = numpy.asarray(supersaturation, dtype=float)  # Converts the input into a numerical array so the function can accept individual values or arrays.

    nucleation_rate = numpy.zeros_like(supersaturation)  # Creates an array of zeros with the same dimensions as the supersaturation input.

    supersaturated_conditions = supersaturation > 1  # Identifies conditions where the solution is supersaturated.

    nucleation_rate[supersaturated_conditions] = nucleation_rate_constant * numpy.exp(-nucleation_barrier_parameter / numpy.log(supersaturation[supersaturated_conditions]) ** 2)  # Calculates nucleation rates only under supersaturated conditions.

    return nucleation_rate  # Returns the calculated nucleation rates.

# PLOT THE FITTED NUCLEATION RATE

predicted_nucleation_rate = nucleation_rate_model(supersaturation_range, nucleation_rate_constant, nucleation_barrier_parameter)  # Calculates predicted nucleation rates using the estimated kinetic parameters.

matplotlib.pyplot.figure()  # Creates a new figure for the nucleation rate comparison.

matplotlib.pyplot.scatter(supersaturation, experimental_nucleation_rate, label="Experimental data")  # Plots the original experimental nucleation measurements.

matplotlib.pyplot.plot(supersaturation_range, predicted_nucleation_rate, label="Fitted model", color="red")  # Plots the fitted nucleation equation as a continuous red line.

matplotlib.pyplot.xlabel("Supersaturation [-]")  # Labels the horizontal axis.

matplotlib.pyplot.ylabel("Nucleation rate [1/(s kg)]")  # Labels the vertical axis and specifies the units.

matplotlib.pyplot.title("Nucleation Rate Parameter Estimation")  # Adds a descriptive title to the graph.

matplotlib.pyplot.legend()  # Displays a legend distinguishing experimental and predicted data.

matplotlib.pyplot.grid(True)  # Adds gridlines to the graph.

# CALCULATE PREDICTIONS AT EXPERIMENTAL CONDITIONS

fitted_growth_rate = growth_rate_model(supersaturation, growth_rate_constant, growth_rate_exponent)  # Calculates the predicted growth rate at each experimental supersaturation value.

fitted_nucleation_rate = nucleation_rate_model(supersaturation, nucleation_rate_constant, nucleation_barrier_parameter)  # Calculates the predicted nucleation rate at each experimental supersaturation value.

# CALCULATE RESIDUALS

growth_rate_residuals = experimental_growth_rate - fitted_growth_rate  # Calculates the difference between experimental and predicted growth rates.

nucleation_rate_residuals = experimental_nucleation_rate - fitted_nucleation_rate  # Calculates the difference between experimental and predicted nucleation rates.

# CALCULATE THE COEFFICIENT OF DETERMINATION

def coefficient_of_determination(experimental_values, predicted_values):  # Defines a reusable function to calculate R-squared.

    residual_sum_of_squares = numpy.sum((experimental_values - predicted_values) ** 2)  # Calculates the sum of squared differences between experimental and predicted values.

    experimental_mean = numpy.mean(experimental_values)  # Calculates the arithmetic mean of the experimental values.

    total_sum_of_squares = numpy.sum((experimental_values - experimental_mean) ** 2)  # Calculates the total variation of the experimental values around their mean.

    coefficient_of_determination_value = 1 - residual_sum_of_squares / total_sum_of_squares  # Calculates R-squared using the statistical equation.

    return coefficient_of_determination_value  # Returns the calculated R-squared value.

growth_rate_r_squared = coefficient_of_determination(experimental_growth_rate, fitted_growth_rate)  # Calculates R-squared for the growth rate model.

nucleation_rate_r_squared = coefficient_of_determination(experimental_nucleation_rate, fitted_nucleation_rate)  # Calculates R-squared for the nucleation rate model.

print("Growth rate R-squared =", growth_rate_r_squared)  # Displays the growth rate R-squared value.

print("Nucleation rate R-squared =", nucleation_rate_r_squared)  # Displays the nucleation rate R-squared value.

# CALCULATE ROOT MEAN SQUARED ERROR

growth_rate_rmse = numpy.sqrt(numpy.mean(growth_rate_residuals ** 2))  # Squares the growth rate residuals, calculates their mean and takes the square root.

nucleation_rate_rmse = numpy.sqrt(numpy.mean(nucleation_rate_residuals ** 2))  # Squares the nucleation rate residuals, calculates their mean and takes the square root.

print("Growth rate RMSE =", growth_rate_rmse, "µm/s")  # Displays the growth rate RMSE with its units.

print("Nucleation rate RMSE =", nucleation_rate_rmse, "1/(s kg)")  # Displays the nucleation rate RMSE with its units.

# EVALUATE THE LOGARITHMIC NUCLEATION FIT

fitted_logarithmic_nucleation_rate = numpy.log(fitted_nucleation_rate[valid_nucleation_data])  # Calculates the natural logarithm of predicted nucleation rates at the valid experimental conditions.

logarithmic_nucleation_r_squared = coefficient_of_determination(linearised_nucleation_rate, fitted_logarithmic_nucleation_rate)  # Calculates R-squared in the same logarithmic space used for parameter estimation.

print("Logarithmic nucleation R-squared =", logarithmic_nucleation_r_squared)  # Displays the goodness of fit for the linearised nucleation equation.

# PLOT GROWTH RATE RESIDUALS

matplotlib.pyplot.figure()  # Creates a new figure for the growth rate residuals.

matplotlib.pyplot.scatter(supersaturation, growth_rate_residuals)  # Plots the growth rate residuals against supersaturation.

matplotlib.pyplot.axhline(y=0, color="red", linestyle="--")  # Adds a horizontal reference line representing zero prediction error.

matplotlib.pyplot.xlabel("Supersaturation [-]")  # Labels the horizontal axis.

matplotlib.pyplot.ylabel("Growth rate residual [µm/s]")  # Labels the vertical axis with the residual units.

matplotlib.pyplot.title("Growth Rate Residual Analysis")  # Adds a descriptive title.

matplotlib.pyplot.grid(True)  # Adds gridlines to the graph.

# PLOT NUCLEATION RATE RESIDUALS

matplotlib.pyplot.figure()  # Creates a separate figure for the nucleation rate residuals.

matplotlib.pyplot.scatter(supersaturation, nucleation_rate_residuals)  # Plots the nucleation rate residuals against supersaturation.

matplotlib.pyplot.axhline(y=0, color="red", linestyle="--")  # Adds a horizontal reference line representing zero prediction error.

matplotlib.pyplot.xlabel("Supersaturation [-]")  # Labels the horizontal axis.

matplotlib.pyplot.ylabel("Nucleation rate residual [1/(s kg)]")  # Labels the vertical axis with the residual units.

matplotlib.pyplot.title("Nucleation Rate Residual Analysis")  # Adds a descriptive title.

matplotlib.pyplot.grid(True)  # Adds gridlines to the graph.

# COMPARE GROWTH AND NUCLEATION KINETICS

kinetic_comparison_figure, growth_rate_axis = matplotlib.pyplot.subplots()  # Creates a new figure and the primary vertical axis for crystal growth.

nucleation_rate_axis = growth_rate_axis.twinx()  # Creates a secondary vertical axis sharing the same supersaturation axis.

growth_rate_axis.plot(supersaturation_range, predicted_growth_rate, color="green", label="Growth rate")  # Plots the fitted growth rate using the primary vertical axis.

nucleation_rate_axis.plot(supersaturation_range, predicted_nucleation_rate, color="red", label="Nucleation rate")  # Plots the fitted nucleation rate using the secondary vertical axis.

growth_rate_axis.set_xlabel("Supersaturation [-]")  # Labels the shared horizontal axis.

growth_rate_axis.set_ylabel("Growth rate [µm/s]", color="green")  # Labels the primary vertical axis in blue.

nucleation_rate_axis.set_ylabel("Nucleation rate [1/(s kg)]", color="red")  # Labels the secondary vertical axis in red.

growth_rate_axis.tick_params(axis="y", labelcolor="blue")  # Changes the growth rate axis numbers to blue.

nucleation_rate_axis.tick_params(axis="y", labelcolor="red")  # Changes the nucleation rate axis numbers to red.

growth_rate_axis.grid(True)  # Adds gridlines using the primary axis.

matplotlib.pyplot.title("Comparison of Growth and Nucleation Kinetics")  # Adds a descriptive title.

kinetic_comparison_figure.tight_layout()  # Adjusts the figure spacing to prevent axis labels from being cut off.

# REFERENCE CRYSTALLIZATION CONDITIONS

initial_concentration = 8  # Defines the initial dissolved solute concentration in g/kg.

operating_temperature = 15  # Defines the reference operating temperature in degrees Celsius.

solubility_pre_exponential_constant = 3.37  # Defines the solubility equation constant in g/kg.

solubility_temperature_coefficient = 0.0359  # Defines the temperature coefficient of the solubility equation in inverse degrees Celsius.

equilibrium_concentration = solubility_pre_exponential_constant * numpy.exp(solubility_temperature_coefficient * operating_temperature)  # Calculates the equilibrium solubility at the operating temperature.

initial_supersaturation = initial_concentration / equilibrium_concentration  # Calculates the initial supersaturation ratio.

initial_growth_rate = growth_rate_model(initial_supersaturation, growth_rate_constant, growth_rate_exponent)  # Calculates the initial crystal growth rate using the fitted growth model.

initial_nucleation_rate = nucleation_rate_model(initial_supersaturation, nucleation_rate_constant, nucleation_barrier_parameter)  # Calculates the initial primary nucleation rate using the fitted nucleation model.

print("Equilibrium concentration =", equilibrium_concentration, "g/kg")  # Displays the equilibrium solubility.

print("Initial supersaturation =", initial_supersaturation)  # Displays the initial supersaturation ratio.

print("Initial growth rate =", initial_growth_rate, "µm/s")  # Displays the initial crystal growth rate.

print("Initial nucleation rate =", initial_nucleation_rate, "1/(s kg)")  # Displays the initial primary nucleation rate.

# HIGHLIGHT THE REFERENCE OPERATING CONDITION

growth_rate_axis.axvline(x=initial_supersaturation, color="black", linestyle="--", label="Initial supersaturation")  # Adds a vertical dashed line indicating the initial reference supersaturation.

growth_rate_axis.legend(loc="upper left")  # Displays the growth rate and reference supersaturation legend.

nucleation_rate_axis.legend(loc="upper right")  # Displays the nucleation rate legend.


# PART 2: POPULATION BALANCE EQUATION

from scipy.integrate import solve_ivp  # Imports the ODE solver

# Seed parameters
mean_seed_length = 100  # Average seed crystal length (µm)
seed_standard_deviation = 10  # Standard deviation of seed length (µm)
initial_seed_mass = 1  # Total initial seed mass (g)

# Particle properties
crystal_density = 1.11e-12  # Crystal density (g/µm³)
volume_shape_factor = (numpy.pi/4) # Dimensionless crystal volume shape factor

# Numerical parameters
maximum_crystal_length = 500  # Maximum crystal length (µm)
bin_length = 1  # Width of each crystal size bin (µm)
maximum_simulation_time = 86400  # Total simulation time (s)

# Mass basis
solvent_mass = 1  # Assumed solvent mass (kg)

number_of_bins = int(maximum_crystal_length / bin_length)  # Calculates the total number of size bins

crystal_length = numpy.arange(bin_length / 2, maximum_crystal_length, bin_length)  # Calculates the centre of each size bin

seed_distribution = (1 / (seed_standard_deviation * numpy.sqrt(2 * numpy.pi))) * numpy.exp(-0.5 * ((crystal_length - mean_seed_length) / seed_standard_deviation)**2)  # Calculates the normal probability density of the seed crystals

seed_distribution = seed_distribution / numpy.sum(seed_distribution * bin_length)  # Normalises the discrete probability distribution

individual_crystal_mass = crystal_density * volume_shape_factor * crystal_length**3  # Calculates the mass of an individual crystal in each bin (g)

average_seed_crystal_mass = numpy.sum(individual_crystal_mass * seed_distribution * bin_length)  # Calculates the average mass of one seed crystal (g)

total_seed_crystals = initial_seed_mass / average_seed_crystal_mass  # Calculates the total number of seed crystals introduced

initial_number_density = total_seed_crystals * seed_distribution  # Converts the probability density into the actual crystal number density

calculated_seed_mass = numpy.sum(individual_crystal_mass * initial_number_density * bin_length)  # Checks the total mass of the initial crystal population

print("Total number of seed crystals:", total_seed_crystals)  # Displays the total initial number of crystals

print("Calculated seed mass:", calculated_seed_mass, "g")  # Confirms that the initial seed mass is 1 g

matplotlib.pyplot.figure(figsize=(8, 5))  # Creates a new figure

matplotlib.pyplot.plot(crystal_length, initial_number_density)  # Plots the initial crystal number density against crystal length

matplotlib.pyplot.xlabel("Crystal length (µm)")  # Labels the horizontal axis

matplotlib.pyplot.ylabel("Number density (crystals/µm)")  # Labels the vertical axis

matplotlib.pyplot.title("Initial Seed Crystal Size Distribution")  # Adds a title to the graph

matplotlib.pyplot.grid(True)  # Adds gridlines to the graph

# DEFINE THE POPULATION BALANCE FUNCTION

def population_balance(time, state_variables):  # Defines the coupled population and liquid mass balances.

    number_density = state_variables[:-1]  # Extracts the crystal number densities from the first 500 state variables.

    concentration = state_variables[-1]  # Extracts the dissolved concentration from the final state variable.

    supersaturation = concentration / equilibrium_concentration  # Calculates the instantaneous supersaturation ratio.

    if supersaturation > 1:  # Checks whether the solution is supersaturated.

        growth_rate = growth_rate_model(supersaturation, growth_rate_constant, growth_rate_exponent)  # Calculates the instantaneous crystal growth rate.

        nucleation_rate = nucleation_rate_model(supersaturation, nucleation_rate_constant, nucleation_barrier_parameter)  # Calculates the instantaneous primary nucleation rate.

    else:  # Defines the behaviour when the solution reaches or falls below saturation.

        growth_rate = 0  # Prevents further crystal growth.

        nucleation_rate = 0  # Prevents further primary nucleation.

# POPULATION BALANCE  

    number_density_derivative = numpy.zeros(number_of_bins)  # Creates an array containing 500 zeros for the population balance derivatives.

    number_density_derivative[0] = (nucleation_rate * solvent_mass - growth_rate * number_density[0]) / bin_length  # Calculates the population balance for the first size bin, including primary nucleation.

    number_density_derivative[1:] = growth_rate * (number_density[:-1] - number_density[1:]) / bin_length  # Calculates the population balances for the remaining 499 size bins.

    # LIQUID MASS BALANCE
    
    crystal_mass_derivative = numpy.sum(individual_crystal_mass * number_density_derivative * bin_length)  # Calculates the rate of change of crystalline mass in g/s.

    concentration_derivative = -crystal_mass_derivative / solvent_mass  # Calculates the rate of depletion of dissolved Optimus in g/(kg s).

    return numpy.append(number_density_derivative, concentration_derivative)  # Returns all 501 derivatives to the ODE solver.


# TEST THE POPULATION BALANCE FUNCTION

initial_state_variables = numpy.append(initial_number_density, initial_concentration)  # Combines the initial population distribution and dissolved concentration.

initial_derivatives = population_balance(0, initial_state_variables)  # Evaluates the population and liquid mass balances at time zero.

print("Number of differential equations:", len(initial_derivatives))  # Displays the total number of differential equations.

print("Initial concentration derivative:", initial_derivatives[-1], "g/(kg s)")  # Displays the initial rate of concentration depletion.

print("Initial crystal mass derivative:", -initial_derivatives[-1] * solvent_mass, "g/s")  # Displays the initial rate of crystalline mass production.

print("Initial crystal number derivative:", numpy.sum(initial_derivatives[:-1]) * bin_length, "crystals/s")  # Displays the initial rate of change of the total crystal population.

maximum_simulation_time = 86400  # Total simulation time (s).

# DEFINE SIMULATION TIME

initial_simulation_time = numpy.linspace(0, 300, 1000)  # Generates 1000 output points during the first five minutes.

remaining_simulation_time = numpy.linspace(300, maximum_simulation_time, 1000)  # Generates 1000 output points for the remaining simulation period.

simulation_time = numpy.unique(numpy.concatenate((initial_simulation_time, remaining_simulation_time)))  # Combines both time arrays and removes duplicate time values.

# SOLVE THE POPULATION BALANCE EQUATIONS

population_balance_solution = solve_ivp(
    population_balance,  # Specifies the function containing the 501 differential equations.
    (0, maximum_simulation_time),  # Defines the start and end times.
    initial_state_variables,  # Specifies the 501 initial conditions.
    t_eval=simulation_time,  # Specifies the times at which results are returned.
    method="BDF",  # Selects an implicit numerical integration method.
    rtol=1e-6,  # Specifies the relative numerical tolerance.
    atol=1e-8  # Specifies the absolute numerical tolerance.
)

# CHECK NUMERICAL INTEGRATION

print("Solver successful:", population_balance_solution.success)  # Checks whether the numerical integration was successful.

print("Solver message:", population_balance_solution.message)  # Displays information about the solver performance.

if not population_balance_solution.success:  # Checks whether the solver failed.

    raise RuntimeError(population_balance_solution.message)  # Stops the program if numerical integration was unsuccessful.

# EXTRACT SIMULATION RESULTS

time = population_balance_solution.t  # Extracts the simulation time values.

number_density_results = population_balance_solution.y[:-1, :]  # Extracts the crystal number densities for all size bins at every time.

concentration_results = population_balance_solution.y[-1, :]  # Extracts the dissolved concentration at every time.

print("Time array dimensions:", time.shape)  # Displays the dimensions of the time array.

print("Number density array dimensions:", number_density_results.shape)  # Displays the dimensions of the crystal population array.

print("Concentration array dimensions:", concentration_results.shape)  # Displays the dimensions of the concentration array.

print("Final dissolved concentration:", concentration_results[-1], "g/kg")  # Displays the dissolved concentration after 24 hours.

# PLOT LIQUID CONCENTRATION EVOLUTION

matplotlib.pyplot.figure(figsize=(8, 5))  # Creates a new figure.

matplotlib.pyplot.plot(time / 3600, concentration_results, label="Liquid concentration")  # Plots dissolved concentration against time in hours.

matplotlib.pyplot.axhline(y=equilibrium_concentration, color="red", linestyle="--", label="Equilibrium concentration")  # Adds the equilibrium solubility reference line.

matplotlib.pyplot.xlabel("Time (h)")  # Labels the horizontal axis.

matplotlib.pyplot.ylabel("Dissolved concentration (g/kg)")  # Labels the vertical axis.

matplotlib.pyplot.title("Liquid Concentration Evolution")  # Adds a descriptive title.

matplotlib.pyplot.legend()  # Displays the legend.

matplotlib.pyplot.grid(True)  # Adds gridlines.

# PLOT INITIAL LIQUID CONCENTRATION EVOLUTION

matplotlib.pyplot.figure(figsize=(8, 5))  # Creates a new figure.

matplotlib.pyplot.plot(time, concentration_results, label="Liquid concentration")  # Plots concentration against time in seconds.

matplotlib.pyplot.axhline(y=equilibrium_concentration, color="red", linestyle="--", label="Equilibrium concentration")  # Displays the equilibrium concentration.

matplotlib.pyplot.xlim(0, 100)  # Restricts the horizontal axis to the first five minutes.

matplotlib.pyplot.xlabel("Time (s)")  # Labels the horizontal axis.

matplotlib.pyplot.ylabel("Dissolved concentration (g/kg)")  # Labels the vertical axis.

matplotlib.pyplot.title("Initial Liquid Concentration Evolution")  # Adds a descriptive title.

matplotlib.pyplot.legend()  # Displays the legend.

matplotlib.pyplot.grid(True)  # Adds gridlines.

# MASS CONSERVATION CHECK

liquid_solute_mass = concentration_results * solvent_mass  # Calculates the dissolved solute mass at every simulation time in grams.

crystal_mass = crystal_density * volume_shape_factor * numpy.sum(crystal_length[:, numpy.newaxis] ** 3 * number_density_results, axis=0) * bin_length  # Calculates the total crystal mass at every simulation time by summing the mass contributions of all 500 size bins.

total_solute_mass = liquid_solute_mass + crystal_mass  # Adds the dissolved and crystalline solute masses at every simulation time.

initial_total_solute_mass = total_solute_mass[0]  # Extracts the total solute mass at the beginning of the simulation.

mass_conservation_error = total_solute_mass - initial_total_solute_mass  # Calculates the deviation from the initial total solute mass throughout the simulation.

percentage_mass_conservation_error = 100 * mass_conservation_error / initial_total_solute_mass  # Expresses the mass conservation error as a percentage of the initial total solute mass.

maximum_mass_conservation_error = numpy.max(numpy.abs(percentage_mass_conservation_error))  # Finds the largest absolute percentage mass conservation error throughout the batch.

print("Initial total solute mass =", initial_total_solute_mass, "g")  # Displays the initial total solute mass.

print("Final total solute mass =", total_solute_mass[-1], "g")  # Displays the final total solute mass.

print("Final crystal mass =", crystal_mass[-1], "g")  # Displays the final crystalline solute mass.

print("Maximum mass conservation error =", maximum_mass_conservation_error, "%")  # Displays the largest percentage mass conservation error.

# PLOT MASS CONSERVATION

matplotlib.pyplot.figure()  # Creates a new figure for the mass conservation analysis.

matplotlib.pyplot.plot(time / 3600, liquid_solute_mass, label="Dissolved solute mass")  # Plots the dissolved solute mass against time in hours.

matplotlib.pyplot.plot(time / 3600, crystal_mass, label="Crystal mass")  # Plots the crystalline solute mass against time in hours.

matplotlib.pyplot.plot(time / 3600, total_solute_mass, label="Total solute mass", linestyle="--")  # Plots the combined solute mass to verify conservation.

matplotlib.pyplot.xlabel("Time (h)")  # Labels the horizontal axis in hours.

matplotlib.pyplot.ylabel("Mass (g)")  # Labels the vertical axis in grams.

matplotlib.pyplot.title("Total Solute Mass Conservation")  # Adds a descriptive title.

matplotlib.pyplot.legend()  # Identifies the three mass curves.

matplotlib.pyplot.grid(True)  # Adds gridlines.

# CRYSTAL NUMBER CONSERVATION CHECK

total_crystal_number = numpy.sum(number_density_results, axis=0) * bin_length  # Integrates the number density across all 500 crystal size bins at every simulation time on the 1 kg basis.

initial_crystal_number = total_crystal_number[0]  # Extracts the initial number of seed crystals.

final_crystal_number = total_crystal_number[-1]  # Extracts the total number of crystals at the end of the batch.

crystal_number_error = total_crystal_number - initial_crystal_number  # Calculates the change in crystal number throughout the simulation.

percentage_crystal_number_error = 100 * crystal_number_error / initial_crystal_number  # Expresses the change in crystal number as a percentage of the initial number.

maximum_crystal_number_error = numpy.max(numpy.abs(percentage_crystal_number_error))  # Finds the largest absolute percentage change in crystal number.

print("Initial crystal number =", initial_crystal_number)  # Displays the initial number of seed crystals.

print("Final crystal number =", final_crystal_number)  # Displays the final number of crystals.

print("Maximum crystal number change =", maximum_crystal_number_error, "%")  # Displays the largest percentage change in crystal number.

# PLOT CRYSTAL NUMBER CONSERVATION

matplotlib.pyplot.figure()  # Creates a new figure for the crystal number analysis.

matplotlib.pyplot.plot(time / 3600, total_crystal_number, label="Total crystal number")  # Plots the total number of crystals against time in hours.

matplotlib.pyplot.axhline(y=initial_crystal_number, color="red", linestyle="--", label="Initial crystal number")  # Adds a reference line representing the initial number of seed crystals.

matplotlib.pyplot.xlabel("Time (h)")  # Labels the horizontal axis.

matplotlib.pyplot.ylabel("Number of crystals")  # Labels the vertical axis.

matplotlib.pyplot.title("Crystal Number Conservation")  # Adds a descriptive title.

matplotlib.pyplot.legend()  # Displays the legend.

matplotlib.pyplot.grid(True)  # Adds gridlines.

matplotlib.pyplot.ticklabel_format(axis="y", style="plain", useOffset=False)  # Displays the actual crystal number without scientific notation or an offset.

matplotlib.pyplot.ylim(initial_crystal_number * 0.99, initial_crystal_number * 1.01)  # Sets the vertical axis limits to within 1% of the initial crystal number.

# CRYSTAL SIZE DISTRIBUTION EVOLUTION

selected_simulation_times = [0, 5, 10, 30, 60, 300, 86400]  # Defines the simulation times at which the crystal size distribution will be plotted, in seconds.

matplotlib.pyplot.figure(figsize=(10, 6))  # Creates a new figure with a width of 10 inches and a height of 6 inches.

for selected_time in selected_simulation_times:  # Loops through each of the selected simulation times.

    time_index = numpy.argmin(numpy.abs(time - selected_time))  # Finds the index of the stored simulation time closest to the selected time.

    selected_number_density = number_density_results[:, time_index]  # Extracts the number density of all 500 crystal size bins at the selected time.

    actual_selected_time = time[time_index]  # Extracts the actual simulation time corresponding to the selected index.

    matplotlib.pyplot.plot(crystal_length, selected_number_density, label=f"{actual_selected_time:.1f} s")  # Plots the crystal size distribution and labels it with the actual simulation time.

matplotlib.pyplot.xlabel("Crystal length (µm)")  # Labels the horizontal axis with crystal length in micrometres.

matplotlib.pyplot.ylabel("Number density (crystals/µm)")  # Labels the vertical axis with crystal number density.

matplotlib.pyplot.title("Crystal Size Distribution Evolution")  # Adds a descriptive title to the graph.

matplotlib.pyplot.xlim(50, 220)  # Restricts the horizontal axis to the region containing the main crystal population.

matplotlib.pyplot.legend()  # Displays a legend identifying each simulation time.

matplotlib.pyplot.grid(True)  # Adds gridlines to improve readability.

# CALCULATE POPULATION MOMENTS

zeroth_moment = total_crystal_number  # Reuses the total crystal number calculated previously.

first_moment = numpy.sum(crystal_length[:, numpy.newaxis] * number_density_results, axis=0) * bin_length  # Calculates the first moment at every simulation time.

second_moment = numpy.sum(crystal_length[:, numpy.newaxis] ** 2 * number_density_results, axis=0) * bin_length  # Calculates the second moment at every simulation time.

third_moment = numpy.sum(crystal_length[:, numpy.newaxis] ** 3 * number_density_results, axis=0) * bin_length  # Calculates the third moment at every simulation time.

# CALCULATE CRYSTAL SIZE STATISTICS

mean_crystal_length = first_moment / zeroth_moment  # Calculates the number-weighted mean crystal length in micrometres.

crystal_length_variance = second_moment / zeroth_moment - mean_crystal_length ** 2  # Calculates the variance of the crystal size distribution.

crystal_length_standard_deviation = numpy.sqrt(crystal_length_variance)  # Calculates the standard deviation in micrometres.

coefficient_of_variation = crystal_length_standard_deviation / mean_crystal_length  # Calculates the dimensionless relative width of the distribution.

# DISPLAY RESULTS

print("Initial mean crystal length =", mean_crystal_length[0], "µm")  # Displays the initial mean crystal length.

print("Final mean crystal length =", mean_crystal_length[-1], "µm")  # Displays the final mean crystal length.

print("Initial standard deviation =", crystal_length_standard_deviation[0], "µm")  # Displays the initial distribution width.

print("Final standard deviation =", crystal_length_standard_deviation[-1], "µm")  # Displays the final distribution width.

print("Initial coefficient of variation =", coefficient_of_variation[0])  # Displays the initial relative distribution width.

print("Final coefficient of variation =", coefficient_of_variation[-1])  # Displays the final relative distribution width.


# QUANTIFY NUMERICAL DIFFUSION

percentage_standard_deviation_increase = 100 * (crystal_length_standard_deviation[-1] - crystal_length_standard_deviation[0]) / crystal_length_standard_deviation[0]  # Calculates the percentage increase in standard deviation.

print("Percentage increase in standard deviation =", percentage_standard_deviation_increase, "%")  # Displays the artificial broadening of the distribution.

# CHECK UPPER CRYSTAL SIZE BOUNDARY

final_bin_number_density = number_density_results[-1, -1]  # Number density in the final size bin at the end of the simulation.

maximum_final_bin_density = numpy.max(number_density_results[-1, :])  # Maximum number density in the final size bin throughout the simulation.

print("Final bin number density =", final_bin_number_density, "crystals/µm")

print("Maximum final bin number density =", maximum_final_bin_density, "crystals/µm")

# METHOD OF MOMENTS MODEL

def method_of_moments(time, state_variables):  # Defines the five coupled differential equations.

    zeroth_moment_value = state_variables[0]  # Extracts the instantaneous total crystal number.

    first_moment_value = state_variables[1]  # Extracts the instantaneous first population moment.

    second_moment_value = state_variables[2]  # Extracts the instantaneous second population moment.

    third_moment_value = state_variables[3]  # Extracts the instantaneous third population moment.

    concentration = state_variables[4]  # Extracts the instantaneous dissolved concentration in g/kg.

    supersaturation = concentration / equilibrium_concentration  # Calculates the instantaneous supersaturation ratio.

    if supersaturation > 1:  # Checks whether the solution is supersaturated.

        growth_rate = growth_rate_model(supersaturation, growth_rate_constant, growth_rate_exponent)  # Calculates the instantaneous crystal growth rate in µm/s.

        nucleation_rate = nucleation_rate_model(supersaturation, nucleation_rate_constant, nucleation_barrier_parameter)  # Calculates the instantaneous primary nucleation rate.

    else:  # Defines the behaviour at or below equilibrium saturation.

        growth_rate = 0  # Prevents further crystal growth.

        nucleation_rate = 0  # Prevents further primary nucleation.

    # CALCULATE MOMENT DERIVATIVES

    zeroth_moment_derivative = nucleation_rate * solvent_mass  # Calculates the rate of change of total crystal number.

    first_moment_derivative = growth_rate * zeroth_moment_value  # Calculates the rate of change of the first moment.

    second_moment_derivative = 2 * growth_rate * first_moment_value  # Calculates the rate of change of the second moment.

    third_moment_derivative = 3 * growth_rate * second_moment_value  # Calculates the rate of change of the third moment.

    # LIQUID MASS BALANCE

    crystal_mass_derivative = crystal_density * volume_shape_factor * third_moment_derivative  # Calculates the rate of increase in crystalline mass in g/s.

    concentration_derivative = -crystal_mass_derivative / solvent_mass  # Calculates the rate of depletion of dissolved solute in g/(kg s).

    return numpy.array([zeroth_moment_derivative, first_moment_derivative, second_moment_derivative, third_moment_derivative, concentration_derivative])  # Returns the five derivatives to the ODE solver.

# DEFINE INITIAL CONDITIONS FOR METHOD OF MOMENTS

initial_moment_state = numpy.array([zeroth_moment[0], first_moment[0], second_moment[0], third_moment[0], concentration_results[0]])  # Combines the four initial population moments and initial liquid concentration into one array.

print("Initial moment conditions:", initial_moment_state)  # Displays the five initial conditions.

# SOLVE METHOD OF MOMENTS

moment_solution = solve_ivp(method_of_moments, (time[0], time[-1]), initial_moment_state, t_eval=time, method="BDF", rtol=1e-8, atol=1e-10)  # Integrates the five differential equations over the same simulation times as the discretised model.

print("Method of moments solver successful:", moment_solution.success)  # Checks whether the numerical integration was successful.

if not moment_solution.success:  # Checks whether the solver failed.

    raise RuntimeError(moment_solution.message)  # Stops the program and displays the solver error if integration failed.

# EXTRACT METHOD OF MOMENTS RESULTS

moment_time = moment_solution.t  # Extracts the simulation time in seconds.

moment_zeroth_moment = moment_solution.y[0, :]  # Extracts the zeroth moment at every simulation time.

moment_first_moment = moment_solution.y[1, :]  # Extracts the first moment at every simulation time.

moment_second_moment = moment_solution.y[2, :]  # Extracts the second moment at every simulation time.

moment_third_moment = moment_solution.y[3, :]  # Extracts the third moment at every simulation time.

moment_concentration = moment_solution.y[4, :]  # Extracts the dissolved concentration at every simulation time.

# CALCULATE METHOD OF MOMENTS STATISTICS

moment_mean_crystal_length = moment_first_moment / moment_zeroth_moment  # Calculates the number-weighted mean crystal length in µm.

moment_crystal_length_variance = moment_second_moment / moment_zeroth_moment - moment_mean_crystal_length ** 2  # Calculates the variance of the crystal size distribution in µm².

moment_crystal_length_standard_deviation = numpy.sqrt(moment_crystal_length_variance)  # Calculates the standard deviation of the crystal size distribution in µm.

moment_coefficient_of_variation = moment_crystal_length_standard_deviation / moment_mean_crystal_length  # Calculates the relative width of the crystal size distribution.

moment_crystal_mass = crystal_density * volume_shape_factor * moment_third_moment  # Calculates the total crystalline mass in grams.

moment_total_solute_mass = moment_concentration * solvent_mass + moment_crystal_mass  # Calculates the combined mass of dissolved and crystalline solute.

# DISPLAY METHOD OF MOMENTS RESULTS

print("\nMETHOD OF MOMENTS RESULTS")  # Displays a heading separating the new results from the previous results.

print("Final dissolved concentration =", moment_concentration[-1], "g/kg")  # Displays the final dissolved concentration.

print("Final crystal mass =", moment_crystal_mass[-1], "g")  # Displays the final crystalline mass.

print("Final crystal number =", moment_zeroth_moment[-1])  # Displays the final total number of crystals.

print("Initial mean crystal length =", moment_mean_crystal_length[0], "µm")  # Displays the initial mean crystal length.

print("Final mean crystal length =", moment_mean_crystal_length[-1], "µm")  # Displays the final mean crystal length.

print("Initial standard deviation =", moment_crystal_length_standard_deviation[0], "µm")  # Displays the initial distribution width.

print("Final standard deviation =", moment_crystal_length_standard_deviation[-1], "µm")  # Displays the final distribution width.

print("Final coefficient of variation =", moment_coefficient_of_variation[-1])  # Displays the final relative distribution width.

print("Final total solute mass =", moment_total_solute_mass[-1], "g")  # Displays the final combined solid and liquid solute mass.

# COMPARE DISSOLVED CONCENTRATION

matplotlib.pyplot.figure()  # Creates a new figure.

matplotlib.pyplot.plot(time, concentration_results, label="Discretised PBE", color="blue")  # Plots the concentration predicted by the discretised model.

matplotlib.pyplot.plot(moment_time, moment_concentration, label="Method of Moments", color="red", linestyle="--")  # Plots the concentration predicted by the method of moments.

matplotlib.pyplot.xlabel("Time (s)")  # Labels the horizontal axis in seconds.

matplotlib.pyplot.ylabel("Dissolved concentration (g/kg)")  # Labels the vertical axis.

matplotlib.pyplot.title("Comparison of Dissolved Concentration")  # Adds a descriptive title.

matplotlib.pyplot.xlim(0, 100)  # Focuses on the initial crystallisation period.

matplotlib.pyplot.legend()  # Identifies the two models.

matplotlib.pyplot.grid(True)  # Adds gridlines.

# COMPARE MEAN CRYSTAL LENGTH

matplotlib.pyplot.figure()  # Creates a new figure.

matplotlib.pyplot.plot(time, mean_crystal_length, label="Discretised PBE", color="blue")  # Plots the mean crystal length predicted by the discretised model.

matplotlib.pyplot.plot(moment_time, moment_mean_crystal_length, label="Method of Moments", color="red", linestyle="--")  # Plots the mean crystal length predicted by the method of moments.

matplotlib.pyplot.xlabel("Time (s)")  # Labels the horizontal axis in seconds.

matplotlib.pyplot.ylabel("Mean crystal length (µm)")  # Labels the vertical axis.

matplotlib.pyplot.title("Comparison of Mean Crystal Length")  # Adds a descriptive title.

matplotlib.pyplot.xlim(0, 100)  # Focuses on the initial crystal growth period.

matplotlib.pyplot.legend()  # Identifies the two models.

matplotlib.pyplot.grid(True)  # Adds gridlines.

# COMPARE CRYSTAL LENGTH STANDARD DEVIATION

matplotlib.pyplot.figure()  # Creates a new figure.

matplotlib.pyplot.plot(time, crystal_length_standard_deviation, label="Discretised PBE", color="blue")  # Plots the standard deviation predicted by the discretised model.

matplotlib.pyplot.plot(moment_time, moment_crystal_length_standard_deviation, label="Method of Moments", color="red", linestyle="--")  # Plots the standard deviation predicted by the method of moments.

matplotlib.pyplot.xlabel("Time (s)")  # Labels the horizontal axis in seconds.

matplotlib.pyplot.ylabel("Standard deviation (µm)")  # Labels the vertical axis.

matplotlib.pyplot.title("Comparison of Crystal Size Distribution Width")  # Adds a descriptive title.

matplotlib.pyplot.xlim(0, 100)  # Focuses on the period during which numerical diffusion occurs.

matplotlib.pyplot.legend()  # Identifies the two models.

matplotlib.pyplot.grid(True)  # Adds gridlines.

# COMPARE CRYSTAL MASS

discretised_crystal_mass = crystal_density * volume_shape_factor * third_moment  # Calculates the crystalline mass predicted by the discretised model.

matplotlib.pyplot.figure()  # Creates a new figure.

matplotlib.pyplot.plot(time, discretised_crystal_mass, label="Discretised PBE", color="blue")  # Plots the crystalline mass predicted by the discretised model.

matplotlib.pyplot.plot(moment_time, moment_crystal_mass, label="Method of Moments", color="red", linestyle="--")  # Plots the crystalline mass predicted by the method of moments.

matplotlib.pyplot.xlabel("Time (s)")  # Labels the horizontal axis in seconds.

matplotlib.pyplot.ylabel("Crystal mass (g)")  # Labels the vertical axis in grams.

matplotlib.pyplot.title("Comparison of Crystal Mass")  # Adds a descriptive title.

matplotlib.pyplot.xlim(0, 100)  # Focuses on the initial crystallisation period.

matplotlib.pyplot.legend()  # Identifies the two models.

matplotlib.pyplot.grid(True)  # Adds gridlines.

# COMPARE GROWTH AND NUCLEATION KINETICS

kinetic_comparison_figure, growth_rate_axis = matplotlib.pyplot.subplots(figsize=(6, 4))

nucleation_rate_axis = growth_rate_axis.twinx()

# Growth rate: fitted model
growth_rate_axis.plot(
    supersaturation_range,
    predicted_growth_rate,
    color="green",
    linewidth=1.5
)

# Growth rate: experimental data
growth_rate_axis.scatter(
    supersaturation,
    experimental_growth_rate,
    color="green",
    s=12
)

# Nucleation rate: fitted model
positive_predictions = predicted_nucleation_rate > 0

nucleation_rate_axis.plot(
    supersaturation_range[positive_predictions],
    predicted_nucleation_rate[positive_predictions],
    color="red",
    linewidth=1.5
)

# Nucleation rate: experimental data
nucleation_rate_axis.scatter(
    filtered_supersaturation,
    filtered_nucleation_rate,
    color="red",
    s=12
)

# Axis labels
growth_rate_axis.set_xlabel("Supersaturation, S [-]")

growth_rate_axis.set_ylabel(
    r"Growth [$\mu$m s$^{-1}$]",
    color="green"
)

nucleation_rate_axis.set_ylabel(
    r"Nucleation [s$^{-1}$ kg$^{-1}$]",
    color="red"
)

# Axis colours
growth_rate_axis.tick_params(axis="y", colors="green")
nucleation_rate_axis.tick_params(axis="y", colors="red")

# Logarithmic nucleation axis
nucleation_rate_axis.set_yscale("log")

# Axis limits
growth_rate_axis.set_xlim(0.9, 3.1)
growth_rate_axis.set_ylim(bottom=0)

# Legend
growth_rate_axis.plot([], [], color="black", label="Model")
growth_rate_axis.scatter([], [], color="black", s=12, label="Experiment")

growth_rate_axis.legend(loc="lower right")

# Title and formatting
growth_rate_axis.set_title("(a) Kinetic Modelling")

kinetic_comparison_figure.tight_layout()

growth_rate_axis.grid(
    True,
    axis="both",
    linestyle="--",
    linewidth=0.5,
    alpha=0.5
)

# SECOND-ORDER POPULATION BALANCE

def population_balance_second_order(time, state_variables):

    number_density = state_variables[:-1]
    concentration = state_variables[-1]

    supersaturation = concentration / equilibrium_concentration

    if supersaturation > 1:

        growth_rate = growth_rate_model(
            supersaturation,
            growth_rate_constant,
            growth_rate_exponent
        )

        nucleation_rate = nucleation_rate_model(
            supersaturation,
            nucleation_rate_constant,
            nucleation_barrier_parameter
        )

    else:

        growth_rate = 0
        nucleation_rate = 0

    number_density_derivative = numpy.zeros(number_of_bins)

    # First bin: primary nucleation boundary condition
    number_density_derivative[0] = (
        nucleation_rate * solvent_mass
        - growth_rate * number_density[0]
    ) / bin_length

    # Second bin: conservative transition to second order
    number_density_derivative[1] = -growth_rate * (
        1.5 * number_density[1]
        - 1.5 * number_density[0]
    ) / bin_length

    # Remaining bins: second-order backward discretisation
    number_density_derivative[2:] = -growth_rate * (
        3 * number_density[2:]
        - 4 * number_density[1:-1]
        + number_density[:-2]
    ) / (2 * bin_length)

    # Liquid mass balance
    crystal_mass_derivative = numpy.sum(
        individual_crystal_mass
        * number_density_derivative
        * bin_length
    )

    concentration_derivative = (
        -crystal_mass_derivative / solvent_mass
    )

    return numpy.append(
        number_density_derivative,
        concentration_derivative
    )

# SOLVE SECOND-ORDER POPULATION BALANCE

second_order_solution = solve_ivp(
    population_balance_second_order,
    (0, maximum_simulation_time),
    initial_state_variables,
    t_eval=simulation_time,
    method="BDF",
    rtol=1e-6,
    atol=1e-8
)

if not second_order_solution.success:
    raise RuntimeError(second_order_solution.message)

second_order_number_density = second_order_solution.y[:-1, :]

second_order_concentration = second_order_solution.y[-1, :]

# SECOND-ORDER POPULATION MOMENTS

second_order_zeroth_moment = numpy.sum(
    second_order_number_density,
    axis=0
) * bin_length

second_order_first_moment = numpy.sum(
    crystal_length[:, numpy.newaxis]
    * second_order_number_density,
    axis=0
) * bin_length

second_order_second_moment = numpy.sum(
    crystal_length[:, numpy.newaxis]**2
    * second_order_number_density,
    axis=0
) * bin_length

# SECOND-ORDER SIZE STATISTICS

second_order_mean = (
    second_order_first_moment
    / second_order_zeroth_moment
)

second_order_standard_deviation = numpy.sqrt(
    second_order_second_moment / second_order_zeroth_moment
    - second_order_mean**2
)

# COMPARE NUMERICAL DISCRETISATION METHODS

matplotlib.pyplot.figure(figsize=(6, 4))

matplotlib.pyplot.plot(
    time,
    crystal_length_standard_deviation,
    color="blue",
    label="First-order FDM",
    linewidth=1.5
)

matplotlib.pyplot.plot(
    second_order_solution.t,
    second_order_standard_deviation,
    color="green",
    label="Second-order FDM",
    linewidth=1.5
)

matplotlib.pyplot.plot(
    moment_time,
    moment_crystal_length_standard_deviation,
    color="red",
    linestyle="--",
    label="MoM",
    linewidth=1.5
)

matplotlib.pyplot.xlabel("Time (s)")
matplotlib.pyplot.ylabel(r"Standard deviation ($\mu$m)")
matplotlib.pyplot.title("(b) Numerical Method Verification")

matplotlib.pyplot.xlim(0, 100)
matplotlib.pyplot.legend()
matplotlib.pyplot.grid(True, linestyle="--", alpha=0.5)
matplotlib.pyplot.tight_layout()

# SECOND-ORDER CRYSTAL SIZE DISTRIBUTION EVOLUTION

selected_simulation_times = [0, 5, 10, 30, 60, 300, 86400]

matplotlib.pyplot.figure(figsize=(10, 6))

for selected_time in selected_simulation_times:

    # Find the closest simulated time
    time_index = numpy.argmin(
        numpy.abs(second_order_solution.t - selected_time)
    )

    # Extract the second-order number density
    selected_number_density = second_order_number_density[:, time_index]

    actual_selected_time = second_order_solution.t[time_index]

    # Plot the crystal size distribution
    matplotlib.pyplot.plot(
        crystal_length,
        selected_number_density,
        label=f"{actual_selected_time:.1f} s"
    )

matplotlib.pyplot.xlabel("Crystal length (µm)")
matplotlib.pyplot.ylabel("Number density (crystals/µm)")
matplotlib.pyplot.title("(b) Crystal Size Distribution Evolution (Second Order)")

matplotlib.pyplot.xlim(50, 220)
matplotlib.pyplot.legend()
matplotlib.pyplot.grid(True)
matplotlib.pyplot.tight_layout()

# LIQUID PHASE COMPARISON: SECOND-ORDER PBE AND MOM

matplotlib.pyplot.figure(figsize=(6, 4))

# Second-order discretised PBE
matplotlib.pyplot.plot(
    second_order_solution.t,
    second_order_concentration,
    color="blue",
    linewidth=1.5,
    label="Second-order PBE"
)

# Method of moments
matplotlib.pyplot.plot(
    moment_time,
    moment_concentration,
    color="red",
    linestyle="--",
    linewidth=1.5,
    label="MoM"
)

# Equilibrium solubility
matplotlib.pyplot.axhline(
    y=equilibrium_concentration,
    color="black",
    linestyle=":",
    linewidth=1.5,
    label="Equilibrium solubility"
)

# Formatting
matplotlib.pyplot.xlabel("Time (s)")
matplotlib.pyplot.ylabel(r"Concentration (g kg$^{-1}$)")
matplotlib.pyplot.title("(d) Liquid Phase Evolution")

matplotlib.pyplot.xlim(0, 100)
matplotlib.pyplot.legend()
matplotlib.pyplot.grid(True, linestyle="--", alpha=0.5)
matplotlib.pyplot.tight_layout()

# COMBINED SOLID AND LIQUID PHASE VERIFICATION

comparison_figure, crystal_axis = matplotlib.pyplot.subplots(
    figsize=(6, 4)
)

concentration_axis = crystal_axis.twinx()

# SOLID PHASE: Second-order PBE
crystal_axis.plot(
    second_order_solution.t,
    second_order_mean,
    color="blue",
    linewidth=1.5
)

# SOLID PHASE: Method of moments
crystal_axis.plot(
    moment_time,
    moment_mean_crystal_length,
    color="red",
    linestyle="--",
    linewidth=1.5
)

# LIQUID PHASE: Second-order PBE
concentration_axis.plot(
    second_order_solution.t,
    second_order_concentration,
    color="darkorange",
    linewidth=1.5
)

# LIQUID PHASE: Method of moments
concentration_axis.plot(
    moment_time,
    moment_concentration,
    color="purple",
    linestyle="--",
    linewidth=1.5
)

# Equilibrium solubility
concentration_axis.axhline(
    equilibrium_concentration,
    color="black",
    linestyle=":",
    linewidth=1,
    alpha=0.6
)

# Axis labels
crystal_axis.set_xlabel("Time (s)")

crystal_axis.set_ylabel(
    r"Mean crystal length ($\mu$m)",
    color="blue"
)

concentration_axis.set_ylabel(
    r"Concentration (g kg$^{-1}$)",
    color="darkorange"
)

# Axis colours
crystal_axis.tick_params(axis="y", colors="blue")
concentration_axis.tick_params(axis="y", colors="darkorange")

# Legend
crystal_axis.plot(
    [], [], color="black",
    linestyle="-", label="Second-order PBE"
)

crystal_axis.plot(
    [], [], color="black",
    linestyle="--", label="MoM"
)

crystal_axis.plot(
    [], [], color="black",
    linestyle=":", label="Equilibrium solubility"
)

crystal_axis.legend(loc="center right", fontsize=8)

# Formatting
crystal_axis.set_xlim(0, 100)
crystal_axis.set_title("(c) PBE–MoM Comparison")
crystal_axis.grid(True, linestyle="--", alpha=0.5)

comparison_figure.tight_layout()


# ============================================================
# PART 4: PREDICTED OPERATING WINDOW
# ============================================================

from scipy.optimize import brentq

# Temperature range for operating-window curves
window_temperatures = numpy.arange(0, 50.1, 2.5)

# Nucleation-derived fractions to investigate
window_limits = [1.0, 5.0]

# Maximum initial supersaturation considered
window_max_supersaturation = 6.0

# Initial population moments from the seed distribution
window_initial_moments = numpy.array([
    zeroth_moment[0],
    first_moment[0],
    second_moment[0],
    third_moment[0]
])

window_initial_seed_number = window_initial_moments[0]

# Store results
window_results = {}


# ============================================================
# SIMULATE ONE OPERATING CONDITION USING METHOD OF MOMENTS
# ============================================================

def simulate_window_condition(temperature, initial_concentration):

    # Calculate equilibrium solubility
    local_solubility = (
        solubility_pre_exponential_constant
        * numpy.exp(
            solubility_temperature_coefficient * temperature
        )
    )

    # Define the coupled moment and liquid-phase equations
    def window_moment_equations(t, state):

        m0, m1, m2, m3, concentration, new_nuclei = state

        supersaturation = concentration / local_solubility

        if supersaturation > 1.0:

            G = float(growth_rate_model(
                supersaturation,
                growth_rate_constant,
                growth_rate_exponent
            ))

            J = float(nucleation_rate_model(
                supersaturation,
                nucleation_rate_constant,
                nucleation_barrier_parameter
            ))

        else:
            G = 0.0
            J = 0.0

        # Method of Moments equations
        dm0_dt = J * solvent_mass
        dm1_dt = G * m0
        dm2_dt = 2.0 * G * m1
        dm3_dt = 3.0 * G * m2

        # Liquid-phase mass balance
        dc_dt = (
            -crystal_density
            * volume_shape_factor
            * dm3_dt
            / solvent_mass
        )

        # Cumulative number of primary nuclei formed
        dnew_dt = J * solvent_mass

        return [
            dm0_dt,
            dm1_dt,
            dm2_dt,
            dm3_dt,
            dc_dt,
            dnew_dt
        ]

    # Initial conditions
    initial_state = numpy.concatenate((
        window_initial_moments,
        [initial_concentration, 0.0]
    ))

    # Solve over 24 hours
    solution = solve_ivp(
        window_moment_equations,
        (0, maximum_simulation_time),
        initial_state,
        method="BDF",
        rtol=1e-7,
        atol=1e-9
    )

    if not solution.success:
        raise RuntimeError(
            f"Simulation failed at "
            f"T={temperature} °C, "
            f"c0={initial_concentration} g/kg: "
            f"{solution.message}"
        )

    # Final crystal population and concentration
    final_m3 = solution.y[3, -1]
    final_concentration = solution.y[4, -1]
    new_crystals = max(float(solution.y[5, -1]), 0.0)

    # Percentage of crystals originating from primary nucleation
    nucleation_fraction = (
        100.0 * new_crystals
        / (window_initial_seed_number + new_crystals)
    )

    # Final crystalline mass
    final_crystal_mass = (
        crystal_density
        * volume_shape_factor
        * final_m3
    )

    # Additional crystal mass produced
    additional_mass = (
        final_crystal_mass - initial_seed_mass
    )

    return (
        nucleation_fraction,
        additional_mass,
        final_concentration
    )


# ============================================================
# FIND CONCENTRATION AT A SPECIFIED NUCLEATION LIMIT
# ============================================================

def find_window_limit(temperature, target_percentage):

    # Calculate equilibrium solubility
    local_solubility = (
        solubility_pre_exponential_constant
        * numpy.exp(
            solubility_temperature_coefficient * temperature
        )
    )

    # Search between saturation and maximum supersaturation
    lower_concentration = local_solubility

    upper_concentration = (
        window_max_supersaturation * local_solubility
    )

    # Difference between predicted and target nucleation
    def fraction_error(concentration):

        fraction, _, _ = simulate_window_condition(
            temperature,
            concentration
        )

        return fraction - target_percentage

    lower_error = fraction_error(lower_concentration)
    upper_error = fraction_error(upper_concentration)

    # Return NaN if the required fraction is not reached
    if lower_error > 0 or upper_error < 0:
        return numpy.nan

    # Find the concentration giving the target percentage
    concentration_limit = brentq(
        fraction_error,
        lower_concentration,
        upper_concentration,
        xtol=1e-5
    )

    return concentration_limit


# ============================================================
# CALCULATE EQUILIBRIUM SOLUBILITY
# ============================================================

window_solubility = (
    solubility_pre_exponential_constant
    * numpy.exp(
        solubility_temperature_coefficient
        * window_temperatures
    )
)


# ============================================================
# CALCULATE THE 1% AND 5% NUCLEATION LIMIT CURVES
# ============================================================

for target_percentage in window_limits:

    concentrations = []

    for temperature in window_temperatures:

        concentration_limit = find_window_limit(
            temperature,
            target_percentage
        )

        concentrations.append(concentration_limit)

        print(
            f"T = {temperature:.1f} °C | "
            f"Nucleation limit = {target_percentage:.0f}% | "
            f"c0 = {concentration_limit:.3f} g/kg"
        )

    window_results[target_percentage] = numpy.array(
        concentrations
    )


# ============================================================
# FIGURE (e): PREDICTED OPERATING WINDOW
# ============================================================

fig_window, window_axis = matplotlib.pyplot.subplots(
    figsize=(6, 4)
)

# Calculate upper plotting limit
finite_values = [window_solubility]

for target_percentage in window_limits:

    values = window_results[target_percentage]
    valid_values = values[numpy.isfinite(values)]

    if len(valid_values) > 0:
        finite_values.append(valid_values)

plot_upper_limit = (
    max(numpy.max(values) for values in finite_values)
    * 1.15
)


# ============================================================
# PLOT EQUILIBRIUM SOLUBILITY
# ============================================================

window_axis.plot(
    window_temperatures,
    window_solubility,
    color="black",
    linewidth=2,
    label="Equilibrium solubility"
)


# ============================================================
# PLOT NUCLEATION LIMIT CURVES
# ============================================================

# 1% nucleation-derived fraction
window_axis.plot(
    window_temperatures,
    window_results[1.0],
    color="royalblue",
    linestyle="--",
    linewidth=2,
    label="1% nucleation limit"
)

# 5% nucleation-derived fraction
window_axis.plot(
    window_temperatures,
    window_results[5.0],
    color="darkorange",
    linestyle=":",
    linewidth=2,
    label="5% nucleation limit"
)


# ============================================================
# SHADE OPERATING REGIONS
# ============================================================

# Region below 1% nucleation-derived crystals
valid_low_region = (
    numpy.isfinite(window_results[1.0])
    & (window_results[1.0] > window_solubility)
)

window_axis.fill_between(
    window_temperatures,
    window_solubility,
    window_results[1.0],
    where=valid_low_region,
    interpolate=True,
    color="royalblue",
    alpha=0.16,
    label="Low-nucleation region (<1%)"
)


# Region between 1% and 5% nucleation
valid_transition_region = (
    numpy.isfinite(window_results[1.0])
    & numpy.isfinite(window_results[5.0])
    & (window_results[5.0] >= window_results[1.0])
)

window_axis.fill_between(
    window_temperatures,
    window_results[1.0],
    window_results[5.0],
    where=valid_transition_region,
    interpolate=True,
    color="gold",
    alpha=0.14,
    label="1–5% nucleation region"
)


# Region above the 5% nucleation limit
valid_high_region = numpy.isfinite(
    window_results[5.0]
)

window_axis.fill_between(
    window_temperatures,
    window_results[5.0],
    plot_upper_limit,
    where=valid_high_region,
    interpolate=True,
    color="darkorange",
    alpha=0.10,
    label="Higher nucleation region (>5%)"
)


# ============================================================
# GRAPH FORMATTING
# ============================================================

window_axis.set_xlabel("Temperature (°C)")

window_axis.set_ylabel(
    "Initial concentration (g/kg)"
)

window_axis.set_title(
    "(d) Predicted Operating Window for Seeded Crystallisation"
)

window_axis.set_xlim(0, 50)

window_axis.set_xticks(
    numpy.arange(0, 51, 10)
)

window_axis.set_ylim(
    0,
    plot_upper_limit
)

window_axis.grid(
    True,
    linestyle="--",
    alpha=0.25
)

window_axis.legend(
    loc="upper left",
    fontsize=7
)

fig_window.tight_layout()


# ============================================================
# REPORT NUCLEATION LIMITS AT 20°C
# ============================================================

print("\n========================================")
print("NUCLEATION LIMITS AT 20°C")
print("========================================")

for target_percentage in window_limits:

    concentration_limit = find_window_limit(
        20.0,
        target_percentage
    )

    print(
        f"{target_percentage:.0f}% nucleation limit: "
        f"{concentration_limit:.3f} g/kg"
    )


# ============================================================
# CHECK FOR MISSING THRESHOLD VALUES
# ============================================================

for target_percentage in window_limits:

    missing = numpy.sum(
        numpy.isnan(window_results[target_percentage])
    )

    if missing > 0:
        print(
            f"WARNING: {missing} temperature points "
            f"did not reach the {target_percentage:.0f}% "
            f"nucleation threshold."
        )


# ============================================================
# END OF PART 4
# ============================================================


matplotlib.pyplot.show()