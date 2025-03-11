# Astrodynamics Visual Calculator

A Streamlit application for visualizing and calculating orbital maneuvers in astrodynamics.

## Migration from poliastro to astrokit (TEST BRANCH)

> **Note**: This branch is a test for the complete migration away from poliastro.

This project has been successfully migrated from using `poliastro` to a custom `astrokit` module that leverages `Skyfield` and `NumPy/SciPy`. The migration was necessary due to compatibility issues with newer versions of Python and dependencies, and is now complete with all functionality preserved.

### Key changes

1. **Custom astrokit module**: Created a complete replacement for all poliastro functionality:

   - Orbit representation and propagation
   - Maneuver calculations (Hohmann, bielliptic)
   - Celestial body definitions
   - Lambert problem solving
   - Position and velocity conversions

2. **Updated visualization**: Modernized plotting using Plotly for:

   - 3D orbit visualizations
   - Ground track plots
   - Lambert problem visualization
   - Orbit transfer plots

3. **Code structure improvements**:
   - More consistent error handling
   - Better separation of UI and calculation logic
   - Improved type annotations and documentation
   - Removed all dependencies on poliastro

## Benefits of the Migration

- **Improved compatibility**: Works with the latest Python versions
- **Reduced dependencies**: Fewer external dependencies
- **Better performance**: Optimized calculations
- **More control**: Custom implementation allows for tailored functionality
- **Easier maintenance**: No reliance on external library updates

## Dependencies

- NumPy
- SciPy
- Astropy
- Skyfield
- Streamlit
- Plotly

## Running the Application

```bash
pip install -r requirements.txt
streamlit run app.py
```

## Features

- Interactive visualization of orbits and maneuvers
- Calculation of orbital maneuvers:
  - Hohmann transfers
  - Bielliptic transfers
  - Lambert transfers
- Groundtrack visualization
- Orbit parameter calculations
- Support for various celestial bodies (Earth, Moon, Mars, etc.)

## Project Structure

- `app.py`: Main Streamlit application
- `astrokit.py`: Custom module replacing poliastro functionality
- `model.py`: Core calculations and data model
- `get_position_velocity.py`: Utilities for calculating position and velocity
- `orbit_transfer_plot.py`: Visualization of orbit transfers
- `lambert_plot.py`: Visualization of Lambert's problem
- `custom_maneuvers.py`: Implementation of custom orbital maneuvers
- `text_content.py`: Text content for the application UI
- `util.py`: Utility functions

## License

MIT License
