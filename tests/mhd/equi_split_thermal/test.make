TESTS := rest.log hlld.log

include ../../test_rules.make

# Generate dependency rules for the tests
hlld.log: hlld.par
rest.log: rest.par
