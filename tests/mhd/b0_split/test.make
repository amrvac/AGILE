TESTS := mixed.log rope.log

include ../../test_rules.make

# Generate dependency rules for the tests
mixed.log: mixed.par
rope.log: rope.par
