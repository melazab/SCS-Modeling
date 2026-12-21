"""Repair legacy saved montage objects whose Python callbacks were absent, and offer to restart FreeCAD on the
anatomy set of a document opened from inside it (fem/scripts/scs_anatomy_switch.py)."""
import scs_restore
scs_restore.install()
import scs_anatomy_switch
scs_anatomy_switch.install()
