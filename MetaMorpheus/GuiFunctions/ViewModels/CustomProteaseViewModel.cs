using EngineLayer;
using Proteomics.ProteolyticDigestion;
using System;
using System.Collections.Generic;
using System.Linq;
using System.Runtime.CompilerServices;
using System.Text.RegularExpressions;
using System.Windows.Input;

namespace GuiFunctions
{
    /// <summary>
    /// The "Create new protease" window: checks a protease as it is typed, and saves it to the user's custom file.
    /// </summary>
    public class CustomProteaseViewModel : BaseViewModel
    {
        // A residue, or the wildcard X with one residue it must not be.
        private const string Residues = @"(?:[A-Z]|X\{[A-Z]\})+";
        private const string Blocker = @"\[[A-Z]\]";

        /// <summary>
        /// The motifs mzLib reads the way they are written. It accepts others without complaint and digests
        /// differently: K cuts before K, K[P][E]| ignores the E, K[PE]| blocks only on P followed by E,
        /// [P]K| blocks on a P after the K, and the empty motif left by a trailing comma cuts everywhere.
        /// </summary>
        private static readonly Regex CutBeforeResidues = new($@"^(?:{Blocker}\||\|(?:{Blocker})?){Residues}$");
        private static readonly Regex CutAfterResidues = new($@"^{Residues}(?:{Blocker}\||\|(?:{Residues})?(?:{Blocker})?)$");

        private string _name = "";
        private string _motif = "";
        private string _psiMsAccession = "";
        private string _psiMsName = "";
        private string _validationMessage = "";

        public CustomProteaseViewModel()
        {
            SaveCommand = new RelayCommand(Save);
            CancelCommand = new RelayCommand(() => RequestClose?.Invoke(this, false));
            Validate();
        }

        /// <summary>Raised with true once the protease is saved, or with false on cancel.</summary>
        public event EventHandler<bool> RequestClose;

        public ICommand SaveCommand { get; }
        public ICommand CancelCommand { get; }

        public string Name { get => _name; set => Set(ref _name, value); }
        public string Motif { get => _motif; set => Set(ref _motif, value); }
        public string PsiMsAccession { get => _psiMsAccession; set => Set(ref _psiMsAccession, value); }
        public string PsiMsName { get => _psiMsName; set => Set(ref _psiMsName, value); }

        /// <summary>The modification the protease leaves where it cuts, as CNBr does. Empty for none.</summary>
        public string CleavageModification { get; set; } = "";

        public List<string> CleavageModifications { get; } =
            GlobalVariables.ProteaseMods.Select(m => m.IdWithMotif).Prepend("").ToList();

        public bool CanSave => ValidationMessage.Length == 0;

        public string ValidationMessage
        {
            get => _validationMessage;
            private set
            {
                _validationMessage = value;
                OnPropertyChanged(nameof(ValidationMessage));
                OnPropertyChanged(nameof(CanSave));
            }
        }

        private void Set(ref string field, string value, [CallerMemberName] string propertyName = null)
        {
            field = value;
            OnPropertyChanged(propertyName);
            Validate();
        }

        private void Validate()
        {
            ValidationMessage = FindProblem() ?? "";
        }

        private string FindProblem()
        {
            string name = Name.Trim();
            if (name.Length == 0)
            {
                return "A protease name is required.";
            }
            if (name.StartsWith('#'))
            {
                return "The name cannot start with '#', which marks a comment in the custom protease file.";
            }
            if (new[] { name, PsiMsAccession, PsiMsName }.Any(GlobalVariables.ContainsTabOrNewline))
            {
                return "Tabs and line breaks are not allowed.";
            }

            // mzLib's names are case-sensitive, but "Trypsin" beside "trypsin" in a list is a trap.
            string taken = ProteaseDictionary.Dictionary.Keys.FirstOrDefault(k => k.Equals(name, StringComparison.OrdinalIgnoreCase));
            if (taken != null)
            {
                return $"There is already a protease named '{taken}'.";
            }

            string motifs = NormalizedMotif();
            if (motifs.Length == 0)
            {
                return "A cleavage motif is required.";
            }
            string unreadable = motifs.Split(',').FirstOrDefault(m => !CutBeforeResidues.IsMatch(m) && !CutAfterResidues.IsMatch(m));
            return unreadable switch
            {
                null => null,
                "" => "There is a comma with no motif beside it.",
                _ => $"'{unreadable}' is not a cleavage motif. Write it like one of the examples."
            };
        }

        private string NormalizedMotif() => Motif.Replace(" ", "").ToUpperInvariant();

        private void Save()
        {
            Validate();
            if (!CanSave)
            {
                return;
            }

            try
            {
                GlobalVariables.AddCustomProtease(Name.Trim(), NormalizedMotif(), PsiMsAccession.Trim(), PsiMsName.Trim(), CleavageModification);
            }
            catch (MetaMorpheusException e)
            {
                ValidationMessage = e.Message;
                return;
            }
            RequestClose?.Invoke(this, true);
        }
    }
}
