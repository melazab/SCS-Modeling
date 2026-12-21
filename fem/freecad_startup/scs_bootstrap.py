"""Bootstrap from an imported module: Init.py's __file__ can name FreeCAD's loader."""
import os
import sys


def initialize():
    repo = os.environ.get('SCS_MODELING_REPO', os.path.dirname(
        os.path.dirname(os.path.dirname(os.path.realpath(__file__)))))
    scripts = os.path.join(repo, 'fem', 'scripts')
    if scripts not in sys.path:
        sys.path.insert(0, scripts)
    # The anatomy set is fixed for the whole session when config.py is first
    # imported, just below (through the montage feature). So a document FreeCAD
    # was started with, which declares its set in its metadata, chooses it now,
    # before any document is open (geometry_sets.select_for_files).
    # Otherwise the GUI starts on the set its last session used (remembered in
    # FreeCAD's preferences), so switching anatomy is a one-time step; freecadcmd
    # tools never follow it.
    gui, prefs = False, None
    try:
        import FreeCAD
        say = FreeCAD.Console.PrintMessage      # the Report view; print() goes nowhere this early
        gui = FreeCAD.ConfigGet('RunMode') == 'Gui'
        prefs = FreeCAD.ParamGet('User parameter:BaseApp/Preferences/Mod/SCSModeling')
    except ImportError:
        say = lambda text: sys.stdout.write(text)  # noqa: E731
    try:
        import geometry_sets
        chosen, what = geometry_sets.select_for_files(sys.argv[1:])
        if not chosen and gui and prefs is not None and 'SCS_GEOMETRY' not in os.environ:
            last = prefs.GetString('AnatomySet', '')
            if last in geometry_sets.SETS and os.path.isdir(geometry_sets.path(last, 'stl')):
                os.environ['SCS_GEOMETRY'] = last
                chosen, what = last, 'the set the last FreeCAD session used'
        if what:
            say('SCS: anatomy set %s -- %s\n' % (chosen or geometry_sets.selected(), what))
        if gui and prefs is not None:
            now = geometry_sets.selected()
            if os.path.isdir(geometry_sets.path(now, 'stl')):
                prefs.SetString('AnatomySet', now)
    except Exception as exc:                   # never stop FreeCAD from starting over this
        say('SCS: could not read the anatomy set of the documents being opened: %s\n' % exc)
    # Explicitly load our installed addon's callbacks before document restore.
    # FreeCAD's restore policy permits already-loaded modules; do not broaden
    # its trusted directory list or disable its import checks.
    import scs_montage_feature
