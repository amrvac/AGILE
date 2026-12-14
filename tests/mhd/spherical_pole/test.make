TESTS := uflow.log diffusion.log

include ../../test_rules.make

# Generate dependency rules for the tests
uflow.log: uflow.par
diffusion.log: diffusion.par
