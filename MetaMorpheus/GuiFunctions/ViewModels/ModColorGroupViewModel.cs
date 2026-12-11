using System.Collections.Generic;
using System.ComponentModel;
using System.Linq;
using System.Windows.Media;

namespace GuiFunctions
{
    /// <summary>
    /// Every residue-specific row of one modification ("Phosphorylation on S", "on T", "on Y"),
    /// so MetaDraw can colour the modification on all of its residues at once.
    /// </summary>
    /// <remarks>
    /// MetaDraw keys PTM colours by modification-with-motif, so each residue has its own row and its
    /// own colour. This groups those rows by <see cref="ModForTreeViewModel.OriginalId"/> and writes
    /// through to them: setting <see cref="SelectedColor"/> runs each row's
    /// <see cref="ModForTreeViewModel.SelectionChanged"/>, exactly as picking the colour on that row
    /// would, so Save persists it the same way.
    /// </remarks>
    public class ModColorGroupViewModel : BaseViewModel
    {
        private bool _applying;

        /// <summary>The modification's name without its motif, e.g. "Phosphorylation".</summary>
        public string Name { get; }

        /// <summary>The residue rows this group colours.</summary>
        public IReadOnlyList<ModForTreeViewModel> Members { get; }

        /// <summary>The distinct motifs the modification is defined on, e.g. "S, T, Y".</summary>
        public string Residues { get; }

        /// <summary>What the picker shows, e.g. "Phosphorylation (S, T, Y)".</summary>
        public string DisplayName { get; }

        public ModColorGroupViewModel(string name, IEnumerable<ModForTreeViewModel> members)
        {
            Name = name;
            Members = members.ToList();
            Residues = string.Join(", ", Members.Select(m => m.Motif)
                .Where(m => !string.IsNullOrEmpty(m)).Distinct().OrderBy(m => m));
            DisplayName = string.IsNullOrEmpty(Residues) ? Name : $"{Name} ({Residues})";

            // A colour picked on a single residue row changes what the group shows (shared or mixed).
            foreach (var member in Members)
                member.PropertyChanged += MemberPropertyChanged;
        }

        /// <summary>
        /// The colour every residue shares, or null when they differ. Setting it colours every residue.
        /// </summary>
        public string SelectedColor
        {
            get
            {
                var colors = Members.Select(m => m.SelectedColor).Distinct().ToList();
                return colors.Count == 1 ? colors[0] : null;
            }
            set
            {
                // A null comes from the picker clearing itself (mixed colours, or a new group selected), not from the user.
                if (string.IsNullOrEmpty(value))
                    return;

                _applying = true;
                try
                {
                    foreach (var member in Members)
                        member.SelectionChanged(value);
                }
                finally
                {
                    _applying = false;
                }
                RaiseColorChanged();
            }
        }

        /// <summary>The shared colour's brush, or transparent when the residues differ.</summary>
        public SolidColorBrush ColorBrush => SelectedColor is { } color
            ? DrawnSequence.ParseColorBrushFromName(color)
            : new SolidColorBrush(Colors.Transparent);

        public override string ToString() => DisplayName;

        private void MemberPropertyChanged(object sender, PropertyChangedEventArgs e)
        {
            if (!_applying && e.PropertyName == nameof(ModForTreeViewModel.SelectedColor))
                RaiseColorChanged();
        }

        private void RaiseColorChanged()
        {
            OnPropertyChanged(nameof(SelectedColor));
            OnPropertyChanged(nameof(ColorBrush));
        }

        /// <summary>
        /// One group per modification name across all categories, sorted by name. Rows built without
        /// an <see cref="ModForTreeViewModel.OriginalId"/> are left out.
        /// </summary>
        /// <remarks>
        /// Grouped across categories because colours are keyed by modification-with-motif, not by
        /// category: two categories holding "X on S" already share one colour.
        /// </remarks>
        public static List<ModColorGroupViewModel> FromModifications(IEnumerable<ModTypeForTreeViewModel> modTypes)
        {
            return modTypes
                .SelectMany(t => t.Children)
                .Where(m => !string.IsNullOrEmpty(m.OriginalId))
                .GroupBy(m => m.OriginalId)
                .OrderBy(g => g.Key, System.StringComparer.OrdinalIgnoreCase)
                .Select(g => new ModColorGroupViewModel(g.Key, g))
                .ToList();
        }
    }
}
