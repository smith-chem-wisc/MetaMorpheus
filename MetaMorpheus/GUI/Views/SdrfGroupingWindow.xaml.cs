using System.Windows;
using GuiFunctions;

namespace MetaMorpheusGUI
{
    /// <summary>
    /// Interaction logic for SdrfGroupingWindow.xaml. The choices and their checks are <see cref="SdrfGroupingViewModel"/>'s.
    /// </summary>
    public partial class SdrfGroupingWindow : Window
    {
        public SdrfGroupingWindow(SdrfGroupingViewModel viewModel)
        {
            InitializeComponent();
            DataContext = viewModel;
        }

        private void Ok_Click(object sender, RoutedEventArgs e)
        {
            if (!((SdrfGroupingViewModel)DataContext).Validate(out string error))
            {
                MessageBoxHelper.Warn(error);
                return;
            }
            DialogResult = true;
        }
    }
}
