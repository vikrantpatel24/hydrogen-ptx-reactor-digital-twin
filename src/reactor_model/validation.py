"""
Published experimental comparison: Figure 4a and Figure 4c.
Only outlet conversion is an exact reported quantity from the figure.
"""

# Flow (L/h): experimental conversion, published 2D simulation conversion
experimental_results = {
    300: (0.90, 0.94),
    150: (1.00, 1.00)
}


def conversion_comparison(flow_L_h, predicted_conversion):
    experiment, paper_simulation = experimental_results[flow_L_h]
    error_pp = 100 * (predicted_conversion - experiment)
    return experiment, paper_simulation, error_pp
