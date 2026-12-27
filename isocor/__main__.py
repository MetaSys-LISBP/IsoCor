"""Start the command-line or graphical interface."""
import sys

if len(sys.argv) > 1:
    from isocor.ui.isocorcli import start_cli
    start_cli()
else:
    from isocor.ui.isocorgui import start_gui
    start_gui()
