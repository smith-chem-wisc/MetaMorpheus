using EngineLayer;
using EngineLayer.SpectrumMatch;
using GuiFunctions.Util;
using System.Windows.Controls;

namespace MetaMorpheusGUI
{
    /// <summary>
    /// The identification filter and its one threshold, as each window whose task identifies shows them. What is shown
    /// and saved is <see cref="TaskWindowIdentificationFilter"/>.
    /// </summary>
    public partial class IdentificationFilterControl : UserControl
    {
        public IdentificationFilterControl()
        {
            InitializeComponent();
            IdentificationFilterComboBox.ItemsSource = TaskWindowIdentificationFilter.Choices;
        }

        /// <summary>What the filter does in this window's task: the second line of the filter's tooltip.</summary>
        public string TaskNote
        {
            get => TaskNoteRun.Text;
            set => TaskNoteRun.Text = value;
        }

        /// <summary>The threshold as typed, for the window's TaskValidator check.</summary>
        public string ThresholdText => FilterThresholdTextBox.Text;

        /// <summary>Shows the loaded task's filter and threshold.</summary>
        public void Load(CommonParameters loaded, bool isRna) => Display(TaskWindowIdentificationFilter.Load(loaded, isRna));

        /// <summary>Shows the filter and threshold of the top-down recommended settings.</summary>
        public void UseTopDownRecommended(bool isRna) => Display(TaskWindowIdentificationFilter.TopDownRecommended(isRna));

        /// <summary>The filter and threshold the window saves: what the controls show.</summary>
        public (FilterType IdentificationFilter, double FilterThreshold) ForSave() =>
            TaskWindowIdentificationFilter.ForSave((FilterType)IdentificationFilterComboBox.SelectedValue, FilterThresholdTextBox.Text);

        private void Display((FilterType Filter, string ThresholdText) shown)
        {
            IdentificationFilterComboBox.SelectedValue = shown.Filter;
            FilterThresholdTextBox.Text = shown.ThresholdText;
        }
    }
}
