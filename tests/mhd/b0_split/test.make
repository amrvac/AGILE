TESTS := mixed.log rope.log zero.log

include ../../test_rules.make

# Generate dependency rules for the tests
mixed.log: mixed.par
rope.log: rope.par
# zero.par has B0 = 0; its reference log is from a build without mhd_b0_split,
# with zeros added for the static variables
zero.log: zero.par
