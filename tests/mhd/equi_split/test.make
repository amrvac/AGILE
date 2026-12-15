TESTS := hllc.log hlld.log rest.log

include ../../test_rules.make

# Generate dependency rules for the tests
hllc.log: hllc.par
hlld.log: hlld.par
rest.log: rest.par
