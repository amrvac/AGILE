TESTS := hll.log rest.log

include ../../test_rules.make

# Generate dependency rules for the tests
hll.log: hll.par
rest.log: rest.par
