Learnings from task: Re-add curve.h include to poke-encrypt-vec-fixtures.h
- Inserted #ifndef CURVE_H guard around #include <curve.h> to avoid duplicate inclusion if curve.h is already included elsewhere.
- Placed include immediately after existing includes (around line 27) to ensure ec_point_52t type is defined where needed.
- Verified the change builds for poke-encrypt-vec-layout.test_poke_lvl1 successfully.
