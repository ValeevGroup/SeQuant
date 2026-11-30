import unittest

from generate_api import parameter_list


class ParameterListTest(unittest.TestCase):
    def test_keeps_parameters_and_qualifiers_only(self):
        cases = {
            "(int a, double b)": "(int a, double b)",
            "(const ExprPtr &expr) const": "(const ExprPtr &expr) const",
            "() const &": "() const &",
            "() &&": "() &&",
            "(int a) const noexcept": "(int a) const",
            "(int a)=0": "(int a)",
            "(int a) override": "(int a)",
            "(T &&t) -> decltype(f(t))": "(T &&t)",
            "(const IndexSpace &s={L\"\", 0})": "(const IndexSpace &s={L\"\", 0})",
            "(std::function< void(int)> f)": "(std::function< void(int)> f)",
            "(std::map< int, std::pair< int, int > > m) const": "(std::map< int, std::pair< int, int > > m) const",
        }
        for argsstring, expected in cases.items():
            with self.subTest(argsstring=argsstring):
                self.assertEqual(parameter_list(argsstring), expected)


if __name__ == "__main__":
    unittest.main()
