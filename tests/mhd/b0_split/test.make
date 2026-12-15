TESTS := mixed-hllc.log rope.log

include ../../test_rules.make

# Generate dependency rules for the tests
mixed-hllc.log: mixed-hllc.par
rope.log: rope.par
