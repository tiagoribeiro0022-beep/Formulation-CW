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

growth_rate_axis.plot(supersaturation_range, predicted_growth_rate, color="blue", label="Growth rate")  # Plots the fitted growth rate using the primary vertical axis.

nucleation_rate_axis.plot(supersaturation_range, predicted_nucleation_rate, color="red", label="Nucleation rate")  # Plots the fitted nucleation rate using the secondary vertical axis.

growth_rate_axis.set_xlabel("Supersaturation [-]")  # Labels the shared horizontal axis.

growth_rate_axis.set_ylabel("Growth rate [µm/s]", color="blue")  # Labels the primary vertical axis in blue.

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

matplotlib.pyplot.show()  # Displays all generated figures.