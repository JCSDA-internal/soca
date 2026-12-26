# External Dependencies

This directory contains the external submodule used by SOCA. Currently, SOCA is the only repository in JEDI that uses this dependency (MOM6), which is why it is maintained as a submodule here rather than as a separate fork.

## Future Improvements

In the future, CMake logic should be added to handle this dependency more efficiently when SOCA is built as part of a larger project:

- When built as part of a larger project, SOCA should link to an existing MOM6 installation rather than rebuilding it
- This would prevent duplicate builds and improve maintenance
